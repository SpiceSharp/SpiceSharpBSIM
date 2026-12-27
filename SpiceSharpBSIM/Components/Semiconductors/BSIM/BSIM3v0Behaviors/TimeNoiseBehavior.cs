using SpiceSharp;
using SpiceSharp.Attributes;
using SpiceSharp.Behaviors;
using SpiceSharp.Components;
using SpiceSharp.Components.NoiseSources;
using SpiceSharp.Simulations;

namespace SpiceSharpBSIM.Components.Semiconductors.BSIM.BSIM3v0Behaviors
{
    /// <summary>
    /// Transient noise behavior for a <see cref="BSIM3v0"/>.
    /// </summary>
    [BehaviorFor(typeof(BSIM3v0)), AddBehaviorIfNo(typeof(ITimeNoiseBehavior))]
    [GeneratedParameters]
    public partial class TimeNoiseBehavior : BiasingBehavior, ITimeNoiseBehavior, IAcceptBehavior
    {
        private readonly ITemperatureSimulationState _temperature;
        private readonly ITimeSimulationState _time;
        private readonly TimeNoiseThermal _rd, _rs, _id;
        private readonly TimeNoiseFlicker _flicker;

        /// <inheritdoc/>
        public double NoiseDensity =>
            _rd.NoiseDensity +
            _rs.NoiseDensity +
            _id.NoiseDensity +
            _flicker.NoiseDensity;

        /// <inheritdoc/>
        /// <remarks>
        /// The noise sources are not connected to the same nodes, so there is no branch with this current.
        /// </remarks>
        double ITimeNoiseSource.Current =>
            _rd.Current +
            _rs.Current +
            _id.Current +
            _flicker.Current;

        /// <summary>
        /// Gets the thermal noise of the drain resistor.
        /// </summary>
        [ParameterName("rd"), ParameterInfo("The thermal noise of the drain resistor")]
        public ITimeNoiseSource ThermalDrain => _rd;

        /// <summary>
        /// Gets the thermal noise of the source resistor.
        /// </summary>
        [ParameterName("rs"), ParameterInfo("The thermal noise of the source resistor")]
        public ITimeNoiseSource ThermalSource => _rs;

        /// <summary>
        /// Gets the shot noise of the drain current.
        /// </summary>
        [ParameterName("id"), ParameterInfo("The shot noise of the drain current")]
        public ITimeNoiseSource ShotDrainCurrent => _id;

        /// <summary>
        /// Gets the flicker noise.
        /// </summary>
        [ParameterName("flicker"), ParameterInfo("The flicker noise")]
        public ITimeNoiseSource Flicker => _flicker;

        /// <summary>
        /// Creates a new <see cref="TimeNoiseBehavior"/>.
        /// </summary>
        /// <param name="context">The binding context.</param>
        public TimeNoiseBehavior(ComponentBindingContext context)
            : base(context)
        {
            _temperature = context.GetState<ITemperatureSimulationState>();
            _time = context.GetState<ITimeSimulationState>();
            var biasing = context.GetState<IBiasingSimulationState>();
            var noise = context.GetState<ITimeNoiseSimulationState>();

            // The random numbers of a noise source depend on its name, so it needs to be unique in the circuit
            _rd = new TimeNoiseThermal(Name.Combine("rd"), noise, biasing, DrainPrimeNode, DrainNode);
            _rs = new TimeNoiseThermal(Name.Combine("rs"), noise, biasing, SourcePrimeNode, SourceNode);
            _id = new TimeNoiseThermal(Name.Combine("id"), noise, biasing, DrainPrimeNode, SourcePrimeNode);
            _flicker = new TimeNoiseFlicker(Name.Combine("flicker"), noise, biasing, DrainPrimeNode, SourcePrimeNode, ModelParameters.Ef);
        }

        /// <inheritdoc/>
        protected override void InitializeStates()
        {
            base.InitializeStates();
            ComputeNoise();
        }

        /// <inheritdoc/>
        void IAcceptBehavior.Probe() { }

        /// <inheritdoc/>
        void IAcceptBehavior.Accept()
        {
            // The noise densities can't be computed while probing, because the last loaded operating point can be one of a
            // rejected timepoint.
            ComputeNoise();
        }

        /// <summary>
        /// Computes the noise densities for the last loaded operating point.
        /// </summary>
        private void ComputeNoise()
        {
            double m = Parameters.M;
            _rd.Compute(_drainConductance * m, _temperature.Temperature);
            _rs.Compute(_sourceConductance * m, _temperature.Temperature);
            _id.Compute(TimeNoiseLimits.Positive(GetChannelNoise()), _temperature.Temperature);

            // The coefficient of flicker noise is its density at 1Hz
            _flicker.Compute(TimeNoiseLimits.Positive(GetFlickerNoise(1.0)), 1.0, 1.0);
        }

        /// <inheritdoc/>
        void ITimeNoiseBehavior.ProbeNoise()
        {
            _rd.ProbeNoise();
            _rs.ProbeNoise();
            _id.ProbeNoise();
            _flicker.ProbeNoise();
        }

        /// <inheritdoc/>
        protected override void Load()
        {
            base.Load();

            // The operating point does not have noise, also if the simulation is run again
            if (_time.UseDc)
                return;
            _rd.InjectNoise();
            _rs.InjectNoise();
            _id.InjectNoise();
            _flicker.InjectNoise();
        }
    }
}
