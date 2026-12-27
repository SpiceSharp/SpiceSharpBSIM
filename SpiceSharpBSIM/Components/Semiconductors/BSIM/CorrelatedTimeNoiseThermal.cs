using SpiceSharp;
using SpiceSharp.Algebra;
using SpiceSharp.Simulations;
using SpiceSharp.Simulations.IntegrationMethods;
using System;

namespace SpiceSharpBSIM.Components.Semiconductors.BSIM
{
    /// <summary>
    /// A time-domain noise source for the part of the channel thermal noise that is correlated with the
    /// induced gate noise. This is the counterpart of <see cref="CorrelatedNoiseThermal"/>.
    /// </summary>
    /// <remarks>
    /// <para>
    /// The small-signal model injects a channel noise current, and a gate noise current that leads it by
    /// 90 degrees with a density that is proportional to <c>(w*tau)^2 / (1 + (w*tau)^2)</c>. Both currents
    /// are derived from a single random signal here: the channel uses it directly, and the gate uses it
    /// after the high-pass filter <c>s*tau / (1 + s*tau)</c>. The density of the gate noise is then the
    /// same as for the small-signal model at any frequency. The phase is 90 degrees well below
    /// <c>1/(2*pi*tau)</c>, and unlike the small-signal model it drops above it, because no causal filter
    /// can have a constant phase of 90 degrees with this magnitude.
    /// </para>
    /// <para>
    /// The filter assumes that the random signal changes linearly during a timestep. This is accurate for
    /// timesteps that resolve the maximum noise frequency, and it is stable for any timestep.
    /// </para>
    /// </remarks>
    public class CorrelatedTimeNoiseThermal : TimeNoiseSource
    {
        private readonly ElementSet<double> _elements;
        private readonly StateValue<(double Input, double Output)> _filter;
        private double _input, _transitTime, _gateAmplitude;
        private bool _reversed;

        /// <summary>
        /// Gets the induced gate noise current for the probed timepoint, flowing out of the gate node.
        /// </summary>
        public double GateCurrent { get; private set; }

        /// <summary>
        /// Gets the density of the induced gate noise far above <c>1/(2*pi*tau)</c>, in A^2/Hz.
        /// </summary>
        public double GateNoiseDensity { get; private set; }

        /// <summary>
        /// Creates a new <see cref="CorrelatedTimeNoiseThermal"/>.
        /// </summary>
        /// <param name="name">The name of the noise source. It has to be unique within the circuit.</param>
        /// <param name="noise">The transient noise simulation state.</param>
        /// <param name="method">The integration method.</param>
        /// <param name="biasing">The biasing simulation state.</param>
        /// <param name="drain">The drain node.</param>
        /// <param name="source">The source node.</param>
        /// <param name="gate">The gate node.</param>
        /// <exception cref="ArgumentNullException">Thrown if any argument is <c>null</c>.</exception>
        public CorrelatedTimeNoiseThermal(string name, ITimeNoiseSimulationState noise, IIntegrationMethod method,
            IBiasingSimulationState biasing, IVariable<double> drain, IVariable<double> source, IVariable<double> gate)
            : base(name, noise)
        {
            if (method == null)
                throw new ArgumentNullException(nameof(method));
            if (biasing == null)
                throw new ArgumentNullException(nameof(biasing));
            _elements = new ElementSet<double>(biasing.Solver, null, new[]
            {
                biasing.Map[drain ?? throw new ArgumentNullException(nameof(drain))],
                biasing.Map[source ?? throw new ArgumentNullException(nameof(source))],
                biasing.Map[gate ?? throw new ArgumentNullException(nameof(gate))]
            });

            // The integration method makes sure that the filter is rolled back for rejected timesteps
            _filter = new StateValue<(double, double)>(2);
            method.RegisterState(_filter);
        }

        /// <summary>
        /// Computes the noise densities.
        /// </summary>
        /// <param name="channel">The conductance that is equivalent to the correlated channel noise.</param>
        /// <param name="gate">The conductance that is equivalent to the induced gate noise at high frequencies.</param>
        /// <param name="transitTime">The time constant of the induced gate noise.</param>
        /// <param name="temperature">The temperature.</param>
        /// <param name="reversed">If <c>true</c>, the drain and source are swapped.</param>
        public void Compute(double channel, double gate, double transitTime, double temperature, bool reversed)
        {
            double factor = 4.0 * Constants.Boltzmann * temperature;
            SetNoiseDensity(factor * channel);
            GateNoiseDensity = factor * gate;
            _gateAmplitude = State.AmplitudeScale * Math.Sqrt(GateNoiseDensity);
            _transitTime = transitTime;
            _reversed = reversed;
        }

        /// <inheritdoc/>
        public override void Initialize(ulong seed)
        {
            base.Initialize(seed);

            // Start from the output that is expected for the drawn input when the filter has settled
            double output = 0.0;
            if (_transitTime > 0.0)
            {
                double a = 2.0 * Math.PI * State.MaximumNoiseFrequency * _transitTime;
                double ratio = 1.0 / (1.0 + 1.0 / a);
                output = _input * (State.BandLimitOrder > 1 ? ratio * ratio : ratio);
            }
            _filter.Value = (_input, output);
            _filter.InitializeHistory();
            GateCurrent = _gateAmplitude * output;
        }

        /// <inheritdoc/>
        public override void ProbeNoise()
        {
            var (input, output) = _filter.GetPreviousValue(1);
            base.ProbeNoise();

            if (_transitTime > 0.0)
            {
                // The exact response to an input that changes linearly
                double steps = State.Point.Z / (2.0 * Math.PI * State.MaximumNoiseFrequency * _transitTime);
                double decay = Math.Exp(-steps);
                double weight = steps > 1e-6 ? (1.0 - decay) / steps : 1.0;
                output = output * decay + (_input - input) * weight;
            }
            else
                output = 0.0;
            _filter.Value = (_input, output);
            GateCurrent = _gateAmplitude * output;
        }

        /// <inheritdoc/>
        protected override double Shape(bool initialize)
            => _input = base.Shape(initialize);

        /// <inheritdoc/>
        public override void InjectNoise()
        {
            if (_reversed)
                _elements.Add(Current + GateCurrent, -Current, -GateCurrent);
            else
                _elements.Add(-Current, Current + GateCurrent, -GateCurrent);
        }
    }
}
