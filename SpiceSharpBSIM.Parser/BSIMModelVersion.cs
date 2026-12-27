using System;
using SpiceSharp;
using SpiceSharp.Entities;
using SpiceSharp.ParameterSets;
using SpiceSharpParser.ModelReaders.Netlist.Spice.Context.Models;

namespace SpiceSharpBSIM.Parser;

/// <summary>
/// Describes the model that should be used for a specific "version" parameter in a .MODEL statement.
/// </summary>
internal sealed class BSIMModelVersion
{
    /// <summary>
    /// Gets a function that creates the parser model. The arguments are the name and the type (nmos or pmos).
    /// </summary>
    public Func<string, string, Model> Create { get; }

    /// <summary>
    /// Gets whether the version should be passed on to the model.
    /// </summary>
    public bool PassVersion { get; }

    /// <summary>
    /// Gets a description of the model that is used instead of the requested version, or <c>null</c>
    /// if the requested version is supported.
    /// </summary>
    public string Replacement { get; }

    private BSIMModelVersion(Func<string, string, Model> create, bool passVersion, string replacement)
    {
        Create = create;
        PassVersion = passVersion;
        Replacement = replacement;
    }

    /// <summary>
    /// Creates a description for a model.
    /// </summary>
    /// <typeparam name="TModel">The model type.</typeparam>
    /// <typeparam name="TParameters">The model parameters type.</typeparam>
    /// <param name="create">Creates the model for a name.</param>
    /// <param name="passVersion">If <c>true</c>, the version is passed on to the model.</param>
    /// <param name="replacement">Describes the model if it replaces an unsupported version.</param>
    /// <returns>The description.</returns>
    public static BSIMModelVersion For<TModel, TParameters>(Func<string, TModel> create, bool passVersion, string replacement = null)
        where TModel : Entity<TParameters>
        where TParameters : IParameterSet, ICloneable<TParameters>, new()
    {
        return new BSIMModelVersion((name, type) =>
        {
            var entity = create(name);
            entity.SetParameter(type.ToLowerInvariant(), true);
            return new Model(name, entity, entity.Parameters);
        }, passVersion, replacement);
    }
}
