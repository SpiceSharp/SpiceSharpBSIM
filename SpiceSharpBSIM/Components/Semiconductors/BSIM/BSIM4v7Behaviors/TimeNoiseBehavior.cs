using SpiceSharp;
using SpiceSharp.Attributes;
using SpiceSharp.Behaviors;
using SpiceSharp.Components;
using SpiceSharp.Components.NoiseSources;
using SpiceSharp.Simulations;

namespace SpiceSharpBSIM.Components.Semiconductors.BSIM.BSIM4v7Behaviors
{
    /// <summary>
    /// Transient noise behavior for a <see cref="BSIM4v7"/>.
    /// </summary>
    [BehaviorFor(typeof(BSIM4v7)), AddBehaviorIfNo(typeof(ITimeNoiseBehavior))]
    [GeneratedParameters]
    public partial class TimeNoiseBehavior : BiasingBehavior, ITimeNoiseBehavior, IAcceptBehavior
    {
        private readonly ITemperatureSimulationState _temperature;
        private readonly ITimeSimulationState _time;
        private readonly ITimeNoiseSimulationState _noise;
        private readonly TimeNoiseThermal _rd, _rs, _id, _rg, _rbps, _rbpd, _rbpb, _rbsb, _rbdb;
        private readonly TimeNoiseShot _nigs, _nigd, _nigb;
        private readonly TimeNoiseFlicker _fl;
        private readonly CorrelatedTimeNoiseThermal _corl;

        /// <inheritdoc/>
        public double NoiseDensity =>
            _rd.NoiseDensity +
            _rs.NoiseDensity +
            (_rg?.NoiseDensity ?? 0.0) +
            (_rbps?.NoiseDensity ?? 0.0) +
            (_rbpd?.NoiseDensity ?? 0.0) +
            (_rbpb?.NoiseDensity ?? 0.0) +
            (_rbsb?.NoiseDensity ?? 0.0) +
            (_rbdb?.NoiseDensity ?? 0.0) +
            _id.NoiseDensity +
            _fl.NoiseDensity +
            _nigs.NoiseDensity +
            _nigd.NoiseDensity +
            _nigb.NoiseDensity +
            (_corl?.NoiseDensity ?? 0.0);

        /// <inheritdoc/>
        /// <remarks>
        /// The noise sources are not connected to the same nodes, so there is no branch with this current.
        /// </remarks>
        double ITimeNoiseSource.Current =>
            _rd.Current +
            _rs.Current +
            (_rg?.Current ?? 0.0) +
            (_rbps?.Current ?? 0.0) +
            (_rbpd?.Current ?? 0.0) +
            (_rbpb?.Current ?? 0.0) +
            (_rbsb?.Current ?? 0.0) +
            (_rbdb?.Current ?? 0.0) +
            _id.Current +
            _fl.Current +
            _nigs.Current +
            _nigd.Current +
            _nigb.Current +
            (_corl?.Current ?? 0.0);

        [ParameterName("rd"), ParameterInfo("The noise due to rd.")]
        public ITimeNoiseSource Rd => _rd;

        [ParameterName("rs"), ParameterInfo("The noise due to rs.")]
        public ITimeNoiseSource Rs => _rs;

        [ParameterName("rg"), ParameterInfo("The noise due to rgeltd.")]
        public ITimeNoiseSource Rg => _rg;

        [ParameterName("rbps"), ParameterInfo("The noise due to rbps.")]
        public ITimeNoiseSource Rbps => _rbps;

        [ParameterName("rbpd"), ParameterInfo("The noise due to rbpd.")]
        public ITimeNoiseSource Rbpd => _rbpd;

        [ParameterName("rbpb"), ParameterInfo("The noise due to rbpb.")]
        public ITimeNoiseSource Rbpb => _rbpb;

        [ParameterName("rbsb"), ParameterInfo("The noise due to rbsb.")]
        public ITimeNoiseSource Rbsb => _rbsb;

        [ParameterName("rbdb"), ParameterInfo("The noise due to rbdb.")]
        public ITimeNoiseSource Rbdb => _rbdb;

        [ParameterName("id"), ParameterInfo("Noise due to id (for tnoiMod2: uncorrelated portion only).")]
        public ITimeNoiseSource Id => _id;

        [ParameterName("1overf"), ParameterInfo("Flicker (1/f) noise.")]
        public ITimeNoiseSource Flicker => _fl;

        [ParameterName("igs"), ParameterInfo("The shot noise due to igs.")]
        public ITimeNoiseSource NoiseIgs => _nigs;

        [ParameterName("igd"), ParameterInfo("The shot noise due to igd.")]
        public ITimeNoiseSource NoiseIgd => _nigd;

        [ParameterName("igb"), ParameterInfo("The shot noise due to igb.")]
        public ITimeNoiseSource NoiseIgb => _nigb;

        [ParameterName("corl"), ParameterInfo("The contribution of correlated drain and induced gate noise.")]
        public ITimeNoiseSource Corl => _corl;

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
            _noise = noise;
            _rd = new TimeNoiseThermal(Name.Combine("rd"), noise, biasing, DrainPrimeNode, DrainNode);
            _rs = new TimeNoiseThermal(Name.Combine("rs"), noise, biasing, SourcePrimeNode, SourceNode);
            if (Parameters.RgateMod.Value == 1 || Parameters.RgateMod.Value == 2)
                _rg = new TimeNoiseThermal(Name.Combine("rg"), noise, biasing, GatePrimeNode, GateNode);
            else if (Parameters.RgateMod.Value == 3)
                _rg = new TimeNoiseThermal(Name.Combine("rg"), noise, biasing, GateMidNode, GateNode);
            if (Parameters.RbodyMod.Value != 0)
            {
                _rbps = new TimeNoiseThermal(Name.Combine("rbps"), noise, biasing, BulkPrimeNode, SourceBulkNode);
                _rbpd = new TimeNoiseThermal(Name.Combine("rbpd"), noise, biasing, BulkPrimeNode, DrainBulkNode);
                _rbpb = new TimeNoiseThermal(Name.Combine("rbpb"), noise, biasing, BulkPrimeNode, BulkNode);
                _rbsb = new TimeNoiseThermal(Name.Combine("rbsb"), noise, biasing, BulkNode, SourceBulkNode);
                _rbdb = new TimeNoiseThermal(Name.Combine("rbdb"), noise, biasing, BulkNode, DrainBulkNode);
            }
            _id = new TimeNoiseThermal(Name.Combine("id"), noise, biasing, DrainPrimeNode, SourcePrimeNode);
            _fl = new TimeNoiseFlicker(Name.Combine("1overf"), noise, biasing, DrainPrimeNode, SourcePrimeNode, ModelParameters.Ef);
            _nigs = new TimeNoiseShot(Name.Combine("igs"), noise, biasing, GatePrimeNode, SourcePrimeNode);
            _nigd = new TimeNoiseShot(Name.Combine("igd"), noise, biasing, GatePrimeNode, DrainPrimeNode);
            _nigb = new TimeNoiseShot(Name.Combine("igb"), noise, biasing, GatePrimeNode, BulkPrimeNode);
            if (ModelParameters.TnoiMod.Value == 2)
            {
                _corl = new CorrelatedTimeNoiseThermal(Name.Combine("corl"), noise, context.GetState<IIntegrationMethod>(), biasing,
                    DrainPrimeNode, SourcePrimeNode, GatePrimeNode);
            }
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
            double temperature = _temperature.Temperature;
            var noise = GetNoiseSources(TimeNoiseLimits.GetPartitionLimit(_noise, temperature));

            _rd.Compute(TimeNoiseLimits.Positive(noise.Rd), temperature);
            _rs.Compute(TimeNoiseLimits.Positive(noise.Rs), temperature);
            _rg?.Compute(TimeNoiseLimits.Positive(noise.Rg), temperature);
            _rbps?.Compute(TimeNoiseLimits.Positive(noise.Rbps), temperature);
            _rbpd?.Compute(TimeNoiseLimits.Positive(noise.Rbpd), temperature);
            _rbpb?.Compute(TimeNoiseLimits.Positive(noise.Rbpb), temperature);
            _rbsb?.Compute(TimeNoiseLimits.Positive(noise.Rbsb), temperature);
            _rbdb?.Compute(TimeNoiseLimits.Positive(noise.Rbdb), temperature);
            _id.Compute(TimeNoiseLimits.Positive(noise.Channel), temperature);
            _nigs.Compute(noise.Igs);
            _nigd.Compute(noise.Igd);
            _nigb.Compute(noise.Igb);

            // The coefficient of flicker noise is its density at 1Hz
            _fl.Compute(TimeNoiseLimits.Positive(GetFlickerNoise(1.0)), 1.0, 1.0);

            if (_corl != null)
            {
                // The channel noise can't be more than fully correlated with the gate noise. The channel noise above is negative
                // or not a number in that case, so the total channel noise stays the same.
                double gate = TimeNoiseLimits.Positive(noise.InducedGate);
                double channel = noise.CorrelatedChannel <= gate ? noise.CorrelatedChannel : gate;
                _corl.Compute(channel, gate, noise.TransitTime, temperature, _mode < 0);
            }
        }

        /// <inheritdoc/>
        void ITimeNoiseBehavior.ProbeNoise()
        {
            _rd.ProbeNoise();
            _rs.ProbeNoise();
            _rg?.ProbeNoise();
            _rbps?.ProbeNoise();
            _rbpd?.ProbeNoise();
            _rbpb?.ProbeNoise();
            _rbsb?.ProbeNoise();
            _rbdb?.ProbeNoise();
            _id.ProbeNoise();
            _fl.ProbeNoise();
            _nigs.ProbeNoise();
            _nigd.ProbeNoise();
            _nigb.ProbeNoise();
            _corl?.ProbeNoise();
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
            _rg?.InjectNoise();
            _rbps?.InjectNoise();
            _rbpd?.InjectNoise();
            _rbpb?.InjectNoise();
            _rbsb?.InjectNoise();
            _rbdb?.InjectNoise();
            _id.InjectNoise();
            _fl.InjectNoise();
            _nigs.InjectNoise();
            _nigd.InjectNoise();
            _nigb.InjectNoise();
            _corl?.InjectNoise();
        }
    }
}
