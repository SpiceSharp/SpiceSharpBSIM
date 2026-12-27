/* ******************************************************************************
   *  BSIM4 4.8.3, updated from 4.8.1 released by Chetan Kumar Dabhi 2/15/2017  *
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
using SpiceSharp.Simulations;
using System;

namespace SpiceSharpBSIM.Components.Semiconductors.BSIM.BSIM4Behaviors
{
    public partial class BiasingBehavior
    {
        // The nodes that are needed for transient noise
        private protected IVariable<double> DrainNode => _drain;
        private protected IVariable<double> SourceNode => _source;
        private protected IVariable<double> DrainPrimeNode => _drainPrime;
        private protected IVariable<double> SourcePrimeNode => _sourcePrime;
        private protected IVariable<double> GateNode => _gate;
        private protected IVariable<double> GatePrimeNode => _gatePrime;
        private protected IVariable<double> GateMidNode => _gateMid;
        private protected IVariable<double> BulkNode => _bulk;
        private protected IVariable<double> BulkPrimeNode => _bulkPrime;
        private protected IVariable<double> DrainBulkNode => _drainBulk;
        private protected IVariable<double> SourceBulkNode => _sourceBulk;

        /// <summary>
        /// Computes the noise sources of the transistor, except for the flicker noise.
        /// </summary>
        /// <param name="partitionLimit">The maximum partition noise for <c>tnoimod=1</c>, relative to the channel conductance.</param>
        /// <returns>The noise sources.</returns>
        /// <remarks>
        /// For <c>tnoimod=1</c>, a part of the channel noise is a voltage in series with the source. It is inversely proportional
        /// to the channel conductance and can exceed the thermal voltage for a transistor that is off. This is harmless for a small-signal
        /// analysis because the gain is small as well, but not if the noise is applied to the transistor itself. The channel noise
        /// is compensated for the gain of the voltage, so limiting the voltage does not change the total noise of the drain current.
        /// </remarks>
        private protected BSIM4NoiseSources GetNoiseSources(double partitionLimit = double.PositiveInfinity)
        {
            var noise = new BSIM4NoiseSources();
            double T0, T1, T2, T3, T4, T5, T6, T7, T8, T9;
            double tmp = 0.0, gdpr, gspr, npart_theta = 0.0, npart_beta = 0.0, igsquare, bodymode;

            /* tnoiMod=2 (v4.7) */
            double eta, Leff, Lvsat, gamma, delta, epsilon, GammaGd0 = 0.0;
            double npart_c, sigrat = 0.0, C0, ctnoi = 0.0;

            double m = Parameters.M * Parameters.MultI;

            if (ModelParameters.TnoiMod == 0)
            {
                if (ModelParameters.RdsMod == 0)
                {
                    gspr = this._sourceConductance;
                    gdpr = this._drainConductance;
                    if (this._grdsw > 0.0)
                        tmp = 1.0 / this._grdsw; /* tmp used below */
                    else
                        tmp = 0.0;
                }
                else
                {
                    gspr = this._gstot;
                    gdpr = this._gdtot;
                    tmp = 0.0;
                }
            }
            else if (ModelParameters.TnoiMod == 1)
            {
                T5 = this._vgsteff / this._esatL;
                T5 *= T5;
                npart_beta = ModelParameters.Rnoia * (1.0 + T5
                           * ModelParameters.Tnoia * Param.BSIM4leff);
                npart_theta = ModelParameters.Rnoib * (1.0 + T5
                            * ModelParameters.Tnoib * Param.BSIM4leff);
                if (npart_theta > 0.9)
                    npart_theta = 0.9;
                if (npart_theta > 0.9 * npart_beta)
                    npart_theta = 0.9 * npart_beta; //4.6.2

                if (ModelParameters.RdsMod == 0)
                {
                    gspr = this._sourceConductance;
                    gdpr = this._drainConductance;
                }
                else
                {
                    gspr = this._gstot;
                    gdpr = this._gdtot;
                }

                // The noise of the internal source node can be limited, see the remarks of this method
                double limit = partitionLimit * this._idovVds * m;
                if (npart_theta * npart_theta > limit)
                    npart_theta = Math.Sqrt(limit);

                if (this._vds >= 0.0)
                    gspr = gspr * (1.0 + npart_theta * npart_theta * gspr
                         / this._idovVds);
                else
                    gdpr = gdpr * (1.0 + npart_theta * npart_theta * gdpr
                         / this._idovVds);
            }
            else
            {   /* tnoiMod=2 (v4.7) */

                if (ModelParameters.RdsMod == 0)
                {
                    gspr = this._sourceConductance;
                    gdpr = this._drainConductance;
                }
                else
                {
                    gspr = this._gstot;
                    gdpr = this._gdtot;
                }
            }

            noise.Rd = gdpr * m;
            noise.Rs = gspr * m;

            if (Parameters.RgateMod == 1)
                noise.Rg = this._grgeltd * m;
            else if (Parameters.RgateMod == 2)
            {
                T0 = 1.0 + this._grgeltd / this._gcrg;
                T1 = T0 * T0;
                noise.Rg = this._grgeltd * m / T1;
            }
            else if (Parameters.RgateMod == 3)
                noise.Rg = this._grgeltd * m;

            bodymode = 5;
            if (Parameters.RbodyMod == 2)
            {
                if ((!ModelParameters.Rbps0.Given) ||
              (!ModelParameters.Rbpd0.Given))
                    bodymode = 1;
                else
             if ((!ModelParameters.Rbsbx0.Given && !ModelParameters.Rbsby0.Given) ||
                  (!ModelParameters.Rbdbx0.Given && !ModelParameters.Rbdby0.Given))
                    bodymode = 3;
            }

            if (Parameters.RbodyMod.Value != 0)
            {
                if (bodymode == 5)
                {
                    noise.Rbps = this._grbps * m;
                    noise.Rbpd = this._grbpd * m;
                    noise.Rbpb = this._grbpb * m;
                    noise.Rbsb = this._grbsb * m;
                    noise.Rbdb = this._grbdb * m;
                }
                if (bodymode == 3)
                {
                    noise.Rbps = this._grbps * m;
                    noise.Rbpd = this._grbpd * m;
                    noise.Rbpb = this._grbpb * m;
                }
                if (bodymode == 1)
                {
                    noise.Rbpb = this._grbpb * m;
                }
            }

            if (ModelParameters.TnoiMod == 2)
            {
                eta = 1.0 - this._vdseff * this._abovVgst2Vtm;
                T0 = 1.0 - eta;
                T1 = 1.0 + eta;
                T2 = T1 + 2.0 * this._abulk * ModelTemperature.Vtm / this._vgsteff;
                Leff = Param.BSIM4leff;
                Lvsat = Leff * (1.0 + this._vdseff / this._esatL);
                T6 = Leff / Lvsat;
                /*Unwanted code for T5 commented*/
                /*T5 = this._vgsteff / this._esatL;
                T5 = T5 * T5;
                */
                gamma = T6 * (0.5 * T1 + T0 * T0 / (6.0 * T2));
                T3 = T2 * T2;
                T4 = T0 * T0;
                T5 = T3 * T3;
                delta = (T1 / T3 - (5.0 * T1 + T2) * T4 / (15.0 * T5) + T4 * T4 / (9.0 * T5 * T2)) / (6.0 * T6 * T6 * T6);
                T7 = T0 / T2;
                epsilon = (T7 - T7 * T7 * T7 / 3.0) / (6.0 * T6);

                T8 = this._vgsteff / this._esatL;
                T8 *= T8;
                npart_c = ModelParameters.Rnoic * (1.0 + T8
                       * ModelParameters.Tnoic * Leff);
                /* Limits added for rnoia, rnoib, rnoic, tnoia, tnoib and tnoic in BSIM4.8.1 */
                bool limitNoise = ModelTemperature.IntVersion >= Version.BSIM4v48V481;
                T9 = gamma * delta;
                if (T9 > 0 || !limitNoise)
                    ctnoi = epsilon / Math.Sqrt(gamma * delta) * (2.5316 * npart_c);
                else
                    ctnoi = 1.0;
                if (limitNoise)
                {
                    if (ctnoi > 1)
                        ctnoi = 1;
                    if (ctnoi < 0)
                        ctnoi = 0;
                }

                npart_beta = ModelParameters.Rnoia * (1.0 + T8
                    * ModelParameters.Tnoia * Leff);
                npart_theta = ModelParameters.Rnoib * (1.0 + T8
                    * ModelParameters.Tnoib * Leff);
                gamma = gamma * (3.0 * npart_beta * npart_beta);
                delta = delta * (3.75 * npart_theta * npart_theta);

                GammaGd0 = gamma * this._noiGd0;
                C0 = this._coxeff * Param.BSIM4weffCV * Parameters.Nf * Param.BSIM4leffCV;
                T0 = C0 / this._noiGd0;

                if ((gamma > 0 && delta > 0) || !limitNoise)
                    sigrat = T0 * Math.Sqrt(delta / gamma);
                else
                    sigrat = 0.0;
            }

            switch (ModelParameters.TnoiMod)
            {
                case 0:
                    T0 = this._ueff * Math.Abs(this._qinv);
                    T1 = T0 * tmp + Param.BSIM4leff
                            * Param.BSIM4leff;
                    noise.Channel = (T0 / T1) * ModelParameters.Ntnoi * m;
                    break;
                case 1:
                    T0 = this._gm + this._gmbs + this._gds;
                    T0 *= T0;
                    igsquare = npart_theta * npart_theta * T0 / this._idovVds;
                    T1 = npart_beta * (this._gm
                    + this._gmbs) + this._gds;
                    T2 = T1 * T1 / this._idovVds;
                    noise.Channel = (T2 - igsquare) * m;
                    break;
                case 2:
                    T2 = GammaGd0;
                    T3 = ctnoi * ctnoi;
                    T4 = 1.0 - T3;
                    noise.Channel = T2 * T4 * m;

                    noise.CorrelatedChannel = T2 * T3 * m;
                    noise.InducedGate = T2 * m;
                    noise.TransitTime = sigrat;
                    break;
            }

            if (this._mode >= 0)
            {
                /* bugfix  */
                noise.Igs = m * (this._igs + this._igcs);
                noise.Igd = m * (this._igd + this._igcd);
            }
            else
            {
                noise.Igs = m * (this._igs + this._igcd);
                noise.Igd = m * (this._igd + this._igcs);
            }
            noise.Igb = m * this._igb;

            return noise;
        }

        /// <summary>
        /// Computes the density of the flicker noise between the internal drain and source nodes.
        /// </summary>
        /// <param name="frequency">The frequency. The density is proportional to <c>1/f^ef</c>.</param>
        /// <returns>The one-sided noise density in A^2/Hz.</returns>
        private protected double GetFlickerNoise(double frequency)
        {
            double mfn = Parameters.M * (Parameters.MultFn.Given ? Parameters.MultFn : Parameters.MultI);
            double T1, T10, T11, Vds, Ssi, Swi;

            switch (ModelParameters.FnoiMod)
            {
                case 0:
                    return mfn * ModelParameters.Kf
                          * Math.Exp(ModelParameters.Af
                          * Math.Log(Math.Max(Math.Abs(this._cd),
                          1e-38)))
                          / (Math.Pow(frequency, ModelParameters.Ef)
                          * Param.BSIM4leff
                          * Param.BSIM4leff
                          * ModelTemperature.Coxe);
                case 1:
                    Vds = this._vds;
                    if (Vds < 0.0)
                        Vds = -Vds;

                    Ssi = Eval1ovFNoise(Vds, frequency, _temperature.Temperature);
                    T10 = ModelParameters.OxideTrapDensityA
                        * Constants.Boltzmann * _temperature.Temperature;
                    T11 = Param.BSIM4weff * Parameters.Nf * Param.BSIM4leff
                        * Math.Pow(frequency, ModelParameters.Ef) * 1.0e10
                        * this._nstar * this._nstar;
                    Swi = T10 / T11 * this._cd
                        * this._cd;
                    T1 = Swi + Ssi;
                    if (T1 > 0.0)
                        return mfn * (Ssi * Swi) / T1;
                    else
                        return 0.0;
            }
            return 0.0;
        }

        private double Eval1ovFNoise(double Vds, double freq, double temp)
        {
            double cd, esat, DelClm, EffFreq, N0, Nl, Leff, Leffsq;
            double T0 = 0.0, T1, T2, T3, T4, T5, T6, T7, T8, T9, Ssi;

            cd = Math.Abs(this._cd);
            Leff = Param.BSIM4leff - 2.0 * ModelParameters.Lintnoi;
            Leffsq = Leff * Leff;
            esat = 2.0 * this._vsattemp / this._ueff;
            if (ModelParameters.Em.Value <= 0.0)
                DelClm = 0.0; /* flicker noise modified -JX  */
            else
            {
                T0 = ((((Vds - this._vdseff) / Param.BSIM4litl)
                           + ModelParameters.Em) / esat);
                DelClm = Param.BSIM4litl * Math.Log(Math.Max(T0, 1e-38));
                if (DelClm < 0.0) DelClm = 0.0;  /* bugfix */
            }
            EffFreq = Math.Pow(freq, ModelParameters.Ef);
            T1 = Constants.Charge * Constants.Charge * Constants.Boltzmann * cd * temp * this._ueff;
            T2 = 1.0e10 * EffFreq * this._abulk * ModelTemperature.Coxe * Leffsq;
            N0 = ModelTemperature.Coxe * this._vgsteff / Constants.Charge;
            Nl = ModelTemperature.Coxe * this._vgsteff
               * (1.0 - this._abovVgst2Vtm * this._vdseff) / Constants.Charge;

            T3 = ModelParameters.OxideTrapDensityA
               * Math.Log(Math.Max(((N0 + this._nstar) / (Nl + this._nstar)), 1e-38));
            T4 = ModelParameters.OxideTrapDensityB * (N0 - Nl);
            T5 = ModelParameters.OxideTrapDensityC * 0.5 * (N0 * N0 - Nl * Nl);

            T6 = Constants.Boltzmann * temp * cd * cd;
            T7 = 1.0e10 * EffFreq * Leffsq * Param.BSIM4weff * Parameters.Nf;
            T8 = ModelParameters.OxideTrapDensityA + ModelParameters.OxideTrapDensityB * Nl
               + ModelParameters.OxideTrapDensityC * Nl * Nl;
            T9 = (Nl + this._nstar) * (Nl + this._nstar);
            Ssi = T1 / T2 * (T3 + T4 + T5) + T6 / T7 * DelClm * T8 / T9;
            return Ssi;
        }
    }
}
