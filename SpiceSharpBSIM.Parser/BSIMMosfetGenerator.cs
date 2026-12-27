using System;
using System.Collections.Generic;
using System.Linq;
using SpiceSharp;
using SpiceSharp.Entities;
using SpiceSharpParser.ModelReaders.Netlist.Spice.Context;
using SpiceSharpParser.ModelReaders.Netlist.Spice.Readers.EntityGenerators;
using SpiceSharpParser.ModelReaders.Netlist.Spice.Readers.EntityGenerators.Components.Semiconductors;
using SpiceSharpParser.Models.Netlist.Spice.Objects;
using SpiceSharpParser.Models.Netlist.Spice.Objects.Parameters;
using Component = SpiceSharp.Components.Component;
using Model = SpiceSharpParser.ModelReaders.Netlist.Spice.Context.Models.Model;

namespace SpiceSharpBSIM.Parser;

/// <summary>
/// A generator for mosfets that can choose between models with different lmin/lmax/wmin/wmax parameters.
/// All mosfets that are not registered here are left to the generator that was used before.
/// </summary>
/// <remarks>
/// The models for "nch" are named "nch.1", "nch.2", etc. The model with min &lt;= size &lt; max is used, or the one with
/// size = max if there is no such model. If none of these fit, then a model that is just called "nch" is used if
/// there is one. The model is chosen for every simulation, right before it is set up. Sizes that change later on,
/// like when sweeping the width of the instance itself, don't change the model anymore.
/// </remarks>
internal sealed class BSIMMosfetGenerator : MosfetGenerator
{
    /// <summary>
    /// The relative tolerance on the limits, to avoid that rounding errors cause a transistor to fall in between models.
    /// </summary>
    private const double Tolerance = 1e-9;

    private readonly IComponentGenerator _original;
    private readonly Dictionary<Type, (Func<string, Component> Create, bool WidthPerFinger)> _binnedMosfets = [];

    /// <summary>
    /// Creates a new <see cref="BSIMMosfetGenerator"/>.
    /// </summary>
    /// <param name="original">The generator for the mosfets that aren't registered here.</param>
    public BSIMMosfetGenerator(IComponentGenerator original)
    {
        _original = original ?? throw new ArgumentNullException(nameof(original));

        // Only mosfets that are added from now on belong here, the default ones could have been changed in the original.
        Mosfets.Clear();
    }

    /// <summary>
    /// Adds a mosfet that can use multiple models depending on its size.
    /// </summary>
    /// <typeparam name="TModel">The model type.</typeparam>
    /// <param name="create">Creates the mosfet for a name.</param>
    /// <param name="widthPerFinger">
    /// If <c>true</c>, the width is divided by the number of fingers to choose the model, unless the instance has wnflag=0.
    /// If <c>false</c>, this is only done if the instance has another wnflag.
    /// </param>
    public void AddBinnedMosfet<TModel>(Func<string, Component> create, bool widthPerFinger = false)
        where TModel : IEntity
        => _binnedMosfets[typeof(TModel)] = (create, widthPerFinger);

    /// <inheritdoc />
    public override IEntity Generate(string componentIdentifier, string originalName, string type, ParameterCollection parameters, IReadingContext context)
    {
        // The original also deals with the errors for missing nodes and models
        var firstModel = parameters.Count < 5 ? null : context.ModelsRegistry.FindModel(parameters.Get(4).Value);
        if (firstModel == null)
            return _original.Generate(componentIdentifier, originalName, type, parameters, context);
        var modelType = firstModel.Entity.GetType();
        if (!_binnedMosfets.TryGetValue(modelType, out var description))
        {
            return Mosfets.ContainsKey(modelType)
                ? base.Generate(componentIdentifier, originalName, type, parameters, context)
                : _original.Generate(componentIdentifier, originalName, type, parameters, context);
        }

        var mosfet = description.Create(componentIdentifier);
        context.CreateNodes(mosfet, parameters);

        // Initial conditions are the only parameters that can have multiple values
        var instanceParameters = new ParameterCollection();
        foreach (Parameter parameter in parameters.Skip(5))
        {
            if (parameter is AssignmentParameter ap && ap.Name.Equals("ic", StringComparison.OrdinalIgnoreCase))
            {
                string[] names = ["icvds", "icvgs", "icvbs"];
                for (int i = 0; i < Math.Min(names.Length, ap.Values.Count); i++)
                    instanceParameters.Add(new AssignmentParameter(names[i], null, [ap.Values[i]], false, ap.LineInfo));
            }
            else
                instanceParameters.Add(parameter);
        }
        SetParameters(context, mosfet, BSIMReaderHelper.SetIntegerParameters(context, mosfet, instanceParameters), type, originalName);

        context.SimulationPreparations.ExecuteActionBeforeSetup(simulation =>
        {
            // The size can be different for each simulation, so it has to be evaluated for the simulation
            var evaluator = context.EvaluationContext.GetSimulationContext(simulation).Evaluator;
            double evaluate(string expression) => evaluator.EvaluateDouble(expression);
            double length = GetValue(mosfet, "l", instanceParameters, evaluate);
            double width = GetValue(mosfet, "w", instanceParameters, evaluate);
            if (IsAssigned("nf", instanceParameters))
            {
                bool perFinger = IsAssigned("wnflag", instanceParameters)
                    ? GetValue(mosfet, "wnflag", instanceParameters, evaluate) != 0.0
                    : description.WidthPerFinger;
                if (perFinger)
                    width /= GetValue(mosfet, "nf", instanceParameters, evaluate);
            }

            var modelName = parameters.Get(4);
            string message = $"Could not find model {modelName.Value} for mosfet {originalName} with W={width:g6} and L={length:g6}";
            var model = FindModel(context, modelName.Value, firstModel, width, length);
            context.ModelsRegistry.SetModel(
                mosfet,
                m => ReferenceEquals(m, model),
                simulation,
                modelName,
                message,
                m => mosfet.Model = m.Name,
                context);

            // Without this, the simulation would continue without model or with the one of the previous simulation
            if (model == null)
                throw new SpiceSharpException(message);
        });
        return mosfet;
    }

    /// <summary>
    /// Finds the model for a size.
    /// </summary>
    /// <param name="context">The context.</param>
    /// <param name="name">The name of the model as specified by the transistor.</param>
    /// <param name="firstModel">The first model for the name, which is in the subcircuit closest to the transistor.</param>
    /// <param name="width">The width.</param>
    /// <param name="length">The length.</param>
    /// <returns>The model, or <c>null</c> if there is no model for the size.</returns>
    private static Model FindModel(IReadingContext context, string name, Model firstModel, double width, double length)
    {
        // The registry already takes care of case sensitivity
        const StringComparison comparison = StringComparison.OrdinalIgnoreCase;

        // Model names start with the names of the subcircuits they are defined in. Don't mix models of different subcircuits.
        int index = $".{firstModel.Name}.".LastIndexOf($".{name}.", comparison);
        string fullName = firstModel.Name.Substring(0, index + name.Length);
        var modelType = firstModel.Entity.GetType();

        Model Find(Func<Model, bool> predicate)
            => context.ModelsRegistry.FindModel(name, m => m.Entity.GetType() == modelType && predicate(m));
        Model FindBin(bool includeMaximumLength, bool includeMaximumWidth)
            => Find(m => m.Name.StartsWith(fullName + ".", comparison) &&
                IsInRange(m, "l", length, includeMaximumLength) &&
                IsInRange(m, "w", width, includeMaximumWidth));

        // Only use the maximum of a bin if there isn't another one that starts there
        return FindBin(false, false)
            ?? FindBin(true, false)
            ?? FindBin(false, true)
            ?? FindBin(true, true)
            ?? Find(m => m.Name.Equals(fullName, comparison));
    }

    private static bool IsInRange(Model model, string name, double value, bool includeMaximum)
    {
        if (model.TryGetSelectionParameter(name + "min", out double min) && value < min * (1.0 - Tolerance))
            return false;
        if (model.TryGetSelectionParameter(name + "max", out double max))
            return value < max * (1.0 - Tolerance) || (includeMaximum && value <= max * (1.0 + Tolerance));
        return true;
    }

    private static AssignmentParameter Find(string name, ParameterCollection parameters)
        => parameters.OfType<AssignmentParameter>().LastOrDefault(p => p.Name.Equals(name, StringComparison.OrdinalIgnoreCase));

    private static bool IsAssigned(string name, ParameterCollection parameters)
        => Find(name, parameters) != null;

    private static double GetValue(IEntity mosfet, string name, ParameterCollection parameters, Func<string, double> evaluate)
    {
        // Parameters that aren't specified still have their default value
        var parameter = Find(name, parameters);
        return parameter != null ? evaluate(parameter.Value) : mosfet.GetProperty<double>(name);
    }
}
