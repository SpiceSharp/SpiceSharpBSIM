using SpiceSharp;
using SpiceSharp.Simulations;
using System;

namespace SpiceSharpBSIM.Components.Semiconductors.BSIM.BSIM3v2Behaviors
{
    public partial class BiasingBehavior
    {
        // The nodes that are needed for transient noise
        private protected IVariable<double> DrainNode => _drain;
        private protected IVariable<double> SourceNode => _source;
        private protected IVariable<double> DrainPrimeNode => _drainPrime;
        private protected IVariable<double> SourcePrimeNode => _sourcePrime;

        /// <summary>
        /// Computes the conductance that has the same thermal noise as the channel.
        /// </summary>
        /// <returns>The conductance.</returns>
        private protected double GetChannelNoise()
        {
            double m = Parameters.M;
            double vds;

            switch (ModelParameters.NoiMod.Value)
            {
                case 1:
                case 3:
                    return 2.0 * Math.Abs(this._gm + this._gds + this._gmbs) / 3.0 * m;
                case 5:
                case 6:
                    vds = Math.Min(this._vds, this._vdsat);
                    return (3.0 - vds / this._vdsat)
                             * Math.Abs(this._gm + this._gds + this._gmbs) / 3.0 * m;
                case 2:
                case 4:
                    /* Added revision dependent code */
                    if (ModelTemperature.IntVersion >= Version.BSIM3v32V324)
                        return m * this._ueff * Math.Abs(this._qinv) /
                            (Param.BSIM3v32leff * Param.BSIM3v32leff + this._ueff * Math.Abs(this._qinv) * this._rds);    /* bugfix */
                    else
                        return m * this._ueff * Math.Abs(this._qinv) / (Param.BSIM3v32leff * Param.BSIM3v32leff);
            }
            return 0.0;
        }

        /// <summary>
        /// Computes the density of the flicker noise between the internal drain and source nodes.
        /// </summary>
        /// <param name="frequency">The frequency. The density is proportional to <c>1/f^ef</c>.</param>
        /// <returns>The one-sided noise density in A^2/Hz.</returns>
        private protected double GetFlickerNoise(double frequency)
        {
            double m = Parameters.M;
            double vgs, vds, T1, T10, T11, Ssi, Swi;

            switch (ModelParameters.NoiMod.Value)
            {
                case 1:
                case 4:
                case 5:
                    return m * ModelParameters.Kf *
                        Math.Exp(ModelParameters.Af * Math.Log(Math.Max(Math.Abs(this._cd), 1e-38))) /
                        (Math.Pow(frequency, ModelParameters.Ef) * Param.BSIM3v32leff * Param.BSIM3v32leff * ModelTemperature.Cox);
                case 2:
                case 3:
                case 6:
                    vgs = this._vgs;
                    vds = this._vds;
                    if (vds < 0.0)
                    {
                        vds = -vds;
                        vgs += vds;
                    }
                    double temp = _temperature.Temperature;

                    /* Added revision dependent code */
                    bool strongInversion = false;
                    if (ModelTemperature.IntVersion >= Version.BSIM3v32V324)
                        Ssi = StrongInversionNoiseEvalNew(vds, frequency, temp);
                    else
                    {
                        strongInversion = vgs >= this._von + 0.1;
                        Ssi = StrongInversionNoiseEvalOld(strongInversion ? vgs : this._von + 0.1, vds, frequency, temp);
                    }

                    if (strongInversion)
                        return m * Ssi;
                    else
                    {
                        T10 = ModelParameters.OxideTrapDensityA * 8.62e-5 * temp;
                        T11 = Param.BSIM3v32weff * Param.BSIM3v32leff * Math.Pow(frequency, ModelParameters.Ef) * 4.0e36;
                        Swi = T10 / T11 * this._cd * this._cd;
                        T1 = Swi + Ssi;
                        return T1 > 0.0 ? m * (Ssi * Swi) / T1 : 0.0;
                    }
            }
            return 0.0;
        }

        /// <summary>
        /// The strong inversion flicker noise since BSIM3v3.2.4.
        /// </summary>
        private double StrongInversionNoiseEvalNew(double Vds, double freq, double temp)
        {
            double cd, esat, DelClm, EffFreq, N0, Nl, Leffsq;
            double T0, T1, T2, T3, T4, T5, T6, T7, T8, T9, Ssi;

            cd = Math.Abs(this._cd);
            Leffsq = Param.BSIM3v32leff * Param.BSIM3v32leff;
            esat = 2.0 * Param.BSIM3v32vsattemp / this._ueff;
            if (ModelParameters.Em <= 0.0) DelClm = 0.0;
            else
            {
                T0 = ((((Vds - this._vdseff) / Param.BSIM3v32litl)
                    + ModelParameters.Em) / esat);
                DelClm = Param.BSIM3v32litl * Math.Log(Math.Max(T0, 1e-38));
                if (DelClm < 0.0) DelClm = 0.0;  /* bugfix */
            }
            EffFreq = Math.Pow(freq, ModelParameters.Ef);
            T1 = Constants.Charge * Constants.Charge * 8.62e-5 * cd * temp * this._ueff;
            T2 = 1.0e8 * EffFreq * this._abulk * ModelTemperature.Cox * Leffsq;
            N0 = ModelTemperature.Cox * this._vgsteff / Constants.Charge;
            Nl = ModelTemperature.Cox * this._vgsteff
                  * (1.0 - this._abovVgst2Vtm * this._vdseff) / Constants.Charge;

            T3 = ModelParameters.OxideTrapDensityA
               * Math.Log(Math.Max(((N0 + 2.0e14) / (Nl + 2.0e14)), 1e-38));
            T4 = ModelParameters.OxideTrapDensityB * (N0 - Nl);
            T5 = ModelParameters.OxideTrapDensityC * 0.5 * (N0 * N0 - Nl * Nl);

            T6 = 8.62e-5 * temp * cd * cd;
            T7 = 1.0e8 * EffFreq * Leffsq * Param.BSIM3v32weff;
            T8 = ModelParameters.OxideTrapDensityA + ModelParameters.OxideTrapDensityB * Nl
               + ModelParameters.OxideTrapDensityC * Nl * Nl;
            T9 = (Nl + 2.0e14) * (Nl + 2.0e14);

            Ssi = T1 / T2 * (T3 + T4 + T5) + T6 / T7 * DelClm * T8 / T9;
            return Ssi;
        }

        /// <summary>
        /// The strong inversion flicker noise before BSIM3v3.2.4.
        /// </summary>
        private double StrongInversionNoiseEvalOld(double vgs, double vds, double freq, double temp)
        {
            double cd, esat, DelClm, EffFreq, N0, Nl, Vgst, Leffsq;
            double T0, T1, T2, T3, T4, T5, T6, T7, T8, T9;

            cd = Math.Abs(this._cd);
            Leffsq = Param.BSIM3v32leff * Param.BSIM3v32leff;
            if (vds > this._vdsat)
            {
                esat = 2.0 * Param.BSIM3v32vsattemp / this._ueff;
                T0 = ((vds - this._vdsat) / Param.BSIM3v32litl + ModelParameters.Em) / esat;
                DelClm = Param.BSIM3v32litl * Math.Log(Math.Max(T0, 1e-38));
            }
            else
                DelClm = 0.0;
            EffFreq = Math.Pow(freq, ModelParameters.Ef);
            T1 = Constants.Charge * Constants.Charge * 8.62e-5 * cd * temp * this._ueff;
            T2 = 1.0e8 * EffFreq * ModelTemperature.Cox * Leffsq;
            Vgst = vgs - this._von;
            N0 = Math.Max(ModelTemperature.Cox * Vgst / Constants.Charge, 0.0);
            Nl = Math.Max(ModelTemperature.Cox * (Vgst - Math.Min(vds, this._vdsat)) / Constants.Charge, 0.0);

            T3 = ModelParameters.OxideTrapDensityA
               * Math.Log(Math.Max((N0 + 2.0e14) / (Nl + 2.0e14), 1e-38));
            T4 = ModelParameters.OxideTrapDensityB * (N0 - Nl);
            T5 = ModelParameters.OxideTrapDensityC * 0.5 * (N0 * N0 - Nl * Nl);

            T6 = 8.62e-5 * temp * cd * cd;
            T7 = 1.0e8 * EffFreq * Leffsq * Param.BSIM3v32weff;
            T8 = ModelParameters.OxideTrapDensityA + ModelParameters.OxideTrapDensityB * Nl
               + ModelParameters.OxideTrapDensityC * Nl * Nl;
            T9 = (Nl + 2.0e14) * (Nl + 2.0e14);

            return T1 / T2 * (T3 + T4 + T5) + T6 / T7 * DelClm * T8 / T9;
        }
    }
}
