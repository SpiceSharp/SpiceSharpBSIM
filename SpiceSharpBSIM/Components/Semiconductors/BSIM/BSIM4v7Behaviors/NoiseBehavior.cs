/* ******************************************************************************
   *  BSIM4 4.7.0, derived from the implementation of BSIM4 4.8.1               *
   *  BSIM4 Model Equations                                                     *
   ******************************************************************************

   ******************************************************************************
   *  Copyright 2017 Regents of the University of California.                   *
   *  All rights reserved.                                                      *
   *                                                                            *
   *  Project Director: Prof. Chenming Hu.                                      *
   *  Authors: Gary W. Ng, Weidong Liu, Xuemei Xi, Mohan Dunga, Wenwei Yang     *
   *           Ali Niknejad, Shivendra Singh Parihar, Chetan Kumar Dabhi        *
   *           Yogesh Singh Chauhan, Sayeef Salahuddin, Chenming Hu             *
   ******************************************************************************

   ******************************************************************************
   *                          CMC In-Code Statement                             *
   *                                                                            *
   *  The Developer agrees that the following statement will appear in the      *
   *  model code that has been adopted as a CMC Standard.                       *
   *                                                                            *
   *  Software is distributed as is, completely without warranty or service     *
   *  support. The University of California and its employees are not liable    *
   *  for the condition or performance of the software.                         *
   *                                                                            *
   *  The University of California owns the copyright and grants users a        *
   *  perpetual, irrevocable, worldwide, non-exclusive, royalty-free license    *
   *  with respect to the software as set forth below.                          *
   *                                                                            *
   *  The University of California hereby disclaims all implied warranties.     *
   *                                                                            *
   *  The University of California grants the users the right to modify,        *
   *  copy, and redistribute the software and documentation, both within        *
   *  the user's organization and externally, subject to the following          *
   *  restrictions:                                                             *
   *                                                                            *
   *  1. The users agree not to charge for the University of California code    *
   *     itself but may charge for additions, extensions, or support.           *
   *                                                                            *
   *  2. In any product based on the software, the users agree to               *
   *     acknowledge the University of California that developed the            *
   *     software. This acknowledgment shall appear in the product              *
   *     documentation.                                                         *
   *                                                                            *
   *  3. Redistributions to others of source code and documentation must        *
   *     retain the copyright notice, disclaimer, and list of conditions.       *
   *                                                                            *
   *  4. Redistributions to others in binary form must reproduce the            *
   *     copyright notice, disclaimer, and list of conditions in the            *
   *     documentation and/or other materials provided with the                 *
   *     distribution.                                                          *
   *                                                                            *
   *  Agreed to on ______Feb. 15, 2017______________                            *
   *                                                                            *
   *  By: ____University of California, Berkeley___                             *
   *      ____Chenming Hu__________________________                             *
   *      ____Professor in Graduate School ________                             *
   *                                                                            *
   ****************************************************************************** */

using SpiceSharp;
using SpiceSharp.Attributes;
using SpiceSharp.Behaviors;
using SpiceSharp.Components;
using SpiceSharp.Components.NoiseSources;
using SpiceSharp.Simulations;
using System;

namespace SpiceSharpBSIM.Components.Semiconductors.BSIM.BSIM4v7Behaviors
{
    /// <summary>
    /// Noise behavior for a <see cref="BSIM4v7"/>.
    /// </summary>
    [BehaviorFor(typeof(BSIM4v7)), AddBehaviorIfNo(typeof(INoiseBehavior))]
    [GeneratedParameters]
    public partial class NoiseBehavior : FrequencyBehavior, INoiseBehavior
    {
        private readonly INoiseSimulationState _state;
        private readonly ITemperatureSimulationState _temperature;
        private readonly NoiseThermal _rd, _rs, _id, _rg, _rbps, _rbpd, _rbpb, _rbsb, _rbdb;
        private readonly NoiseShot _nigs, _nigd, _nigb;
        private readonly NoiseGain _fl;
        private CorrelatedNoiseThermal _corl;

        /// <inheritdoc/>
        [ParameterName("noise"), ParameterInfo("The total output noise density")]
        public double OutputNoiseDensity =>
            _rd.OutputNoiseDensity +
            _rs.OutputNoiseDensity +
            (_rg?.OutputNoiseDensity ?? 0.0) +
            (_rbps?.OutputNoiseDensity ?? 0.0) +
            (_rbpd?.OutputNoiseDensity ?? 0.0) +
            (_rbpb?.OutputNoiseDensity ?? 0.0) +
            (_rbsb?.OutputNoiseDensity ?? 0.0) +
            (_rbdb?.OutputNoiseDensity ?? 0.0) +
            _id.OutputNoiseDensity + 
            _fl.OutputNoiseDensity +
            _nigs.OutputNoiseDensity + 
            _nigd.OutputNoiseDensity +
            _nigb.OutputNoiseDensity +
            (_corl?.OutputNoiseDensity ?? 0.0);

        /// <inheritdoc/>
        [ParameterName("onoise"), ParameterInfo("The total integrated output noise")]
        public double TotalOutputNoise =>
            _rd.TotalOutputNoise +
            _rs.TotalOutputNoise +
            (_rg?.TotalOutputNoise ?? 0.0) +
            (_rbps?.TotalOutputNoise ?? 0.0) +
            (_rbpd?.TotalOutputNoise ?? 0.0) +
            (_rbpb?.TotalOutputNoise ?? 0.0) +
            (_rbsb?.TotalOutputNoise ?? 0.0) +
            (_rbdb?.TotalOutputNoise ?? 0.0) +
            _id.TotalOutputNoise +
            _fl.TotalOutputNoise +
            _nigs.TotalOutputNoise +
            _nigd.TotalOutputNoise +
            _nigb.TotalOutputNoise +
            (_corl?.TotalOutputNoise ?? 0.0);

        /// <inheritdoc/>
        [ParameterName("inoise"), ParameterInfo("The total integrated input noise")]
        public double TotalInputNoise =>
            _rd.TotalInputNoise +
            _rs.TotalInputNoise +
            (_rg?.TotalInputNoise ?? 0.0) +
            (_rbps?.TotalInputNoise ?? 0.0) +
            (_rbpd?.TotalInputNoise ?? 0.0) +
            (_rbpb?.TotalInputNoise ?? 0.0) +
            (_rbsb?.TotalInputNoise ?? 0.0) +
            (_rbdb?.TotalInputNoise ?? 0.0) +
            _id.TotalInputNoise +
            _fl.TotalInputNoise +
            _nigs.TotalInputNoise +
            _nigd.TotalInputNoise +
            _nigb.TotalInputNoise +
            (_corl?.TotalInputNoise ?? 0.0);

        [ParameterName("rd"), ParameterInfo("The noise due to rd.")]
        public INoiseSource Rd => _rd;
        [ParameterName("rs"), ParameterInfo("The noise due to rs.")]
        public INoiseSource Rs => _rs;
        [ParameterName("rg"), ParameterInfo("The noise due to rgeltd.")]
        public INoiseSource Rg => _rg;
        [ParameterName("rbps"), ParameterInfo("The noise due to rbps.")]
        public INoiseSource Rbps => _rbps;
        [ParameterName("rbpd"), ParameterInfo("The noise due to rbpd.")]
        public INoiseSource Rbpd => _rbpd;
        [ParameterName("rbpb"), ParameterInfo("The noise due to rbpb.")]
        public INoiseSource Rbpb => _rbpb;
        [ParameterName("rbsb"), ParameterInfo("The noise due to rbsb.")]
        public INoiseSource Rbsb => _rbsb;
        [ParameterName("rbdb"), ParameterInfo("The noise due to rbdb.")]
        public INoiseSource Rbdb => _rbdb;
        [ParameterName("id"), ParameterInfo("Noise due to id (for tnoiMod2: uncorrelated portion only).")]
        public INoiseSource Id => _id;
        [ParameterName("1overf"), ParameterInfo("Flicker (1/f) noise.")]
        public INoiseSource Flicker => _fl;
        [ParameterName("igs"), ParameterInfo("The shot noise due to igs.")]
        public INoiseSource NoiseIgs => _nigs;
        [ParameterName("igd"), ParameterInfo("The shot noise due to igd.")]
        public INoiseSource NoiseIgd => _nigd;
        [ParameterName("igb"), ParameterInfo("The shot noise due to igb.")]
        public INoiseSource NoiseIgb => _nigb;
        [ParameterName("corl"), ParameterInfo("The contribution of correlated drain and induced gate noise.")]
        public INoiseSource Corl => _corl;

        /// <summary>
        /// Creates a new <see cref="NoiseBehavior"/>.
        /// </summary>
        /// <param name="context">The context.</param>
        public NoiseBehavior(ComponentBindingContext context)
            : base(context)
        {
            _state = context.GetState<INoiseSimulationState>();
            _temperature = context.GetState<ITemperatureSimulationState>();
            _rd = new NoiseThermal("rd", _drainPrime, _drain);
            _rs = new NoiseThermal("rs", _sourcePrime, _source);
            if (Parameters.RgateMod.Value == 1 || Parameters.RgateMod.Value == 2)
                _rg = new NoiseThermal("rg", _gatePrime, _gate);
            else if (Parameters.RgateMod.Value == 3)
                _rg = new NoiseThermal("rg", _gateMid, _gate);
            if (Parameters.RbodyMod.Value != 0)
            {
                _rbps = new NoiseThermal("rbps", _bulkPrime, _sourceBulk);
                _rbpd = new NoiseThermal("rbpd", _bulkPrime, _drainBulk);
                _rbpb = new NoiseThermal("rbpb", _bulkPrime, _bulk);
                _rbsb = new NoiseThermal("rbsb", _bulk, _sourceBulk);
                _rbdb = new NoiseThermal("rbdb", _bulk, _drainBulk);
            }
            _id = new NoiseThermal("id", _drainPrime, _sourcePrime);
            _fl = new NoiseGain("1overf", _drainPrime, _sourcePrime);

            _nigs = new NoiseShot("igs", _gatePrime, _sourcePrime);
            _nigd = new NoiseShot("igd", _gatePrime, _drainPrime);
            _nigb = new NoiseShot("igb", _gatePrime, _bulkPrime);
        }

        /// <inheritdoc />
        void INoiseSource.Initialize()
        {
            _rd.Initialize();
            _rs.Initialize();
            _rg?.Initialize();
            _rbps?.Initialize();
            _rbpd?.Initialize();
            _rbpb?.Initialize();
            _rbsb?.Initialize();
            _rbdb?.Initialize();
            _id.Initialize();
            _fl.Initialize();
            _nigs.Initialize();
            _nigd.Initialize();
            _nigb.Initialize();
            if (this._mode > 0)
                _corl = new CorrelatedNoiseThermal("corl", _drainPrime, _sourcePrime, _gatePrime, _sourcePrime);
            else
                _corl = new CorrelatedNoiseThermal("corl", _sourcePrime, _drainPrime, _gatePrime, _drainPrime);
        }

        /// <inheritdoc />
        void INoiseBehavior.Load() { }

        /// <inheritdoc />
        void INoiseBehavior.Compute()
        {
            double frequency = _state.Point.Value.Frequency;
            double temperature = _temperature.Temperature;
            var noise = GetNoiseSources();

            _rd.Compute(noise.Rd, temperature);
            _rs.Compute(noise.Rs, temperature);
            _rg?.Compute(noise.Rg, temperature);
            _rbps?.Compute(noise.Rbps, temperature);
            _rbpd?.Compute(noise.Rbpd, temperature);
            _rbpb?.Compute(noise.Rbpb, temperature);
            _rbsb?.Compute(noise.Rbsb, temperature);
            _rbdb?.Compute(noise.Rbdb, temperature);
            _id.Compute(noise.Channel, temperature);
            _fl.Compute(GetFlickerNoise(frequency));
            _nigs.Compute(noise.Igs);
            _nigd.Compute(noise.Igd);
            _nigb.Compute(noise.Igb);

            // Evaluate output noise due to two correlated noise sources
            // We have already reconnected the source at this point
            // We don't need to discrimate based on Mode - Sven Boulanger 20220725
            double wt = 2.0 * Math.PI * frequency * noise.TransitTime;
            _corl?.Compute(noise.CorrelatedChannel, noise.InducedGate * (wt * wt / (1.0 + wt * wt)), 0.5 * Math.PI, temperature);
        }
    }
}
