using SpiceSharp;
using SpiceSharp.Simulations;
using System;

namespace SpiceSharpBSIM.Components.Semiconductors.BSIM.BSIM3v1Behaviors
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
            switch (ModelParameters.NoiMod.Value)
            {
                case 1:
                case 3:
                    return 2.0 / 3.0 * Math.Abs(this._gm + this._gds + this._gmbs) * Parameters.M;
                case 2:
                case 4:
                    return this._ueff * Math.Abs((this._qinv * Parameters.M) / (Param.BSIM3v1leff * Param.BSIM3v1leff));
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
            double vgs, vds, Slimit, T1, T10, T11, Ssi, Swi;

            switch (ModelParameters.NoiMod.Value)
            {
                case 1:
                case 4:
                    return ModelParameters.Kf * Math.Exp(ModelParameters.Af
                  * Math.Log(Math.Max(Math.Abs(this._cd * Parameters.M), 1e-38))) /
                  (Math.Pow(frequency, ModelParameters.Ef) * Param.BSIM3v1leff * Param.BSIM3v1leff * ModelTemperature.Cox);
                case 2:
                case 3:
                    vgs = this._vgs;
                    vds = this._vds;
                    if (vds < 0.0)
                    {
                        vds = -vds;
                        vgs = vgs + vds;
                    }
                    if (vgs >= this._von + 0.1)
                    {
                        Ssi = StrongInversionNoiseEval_b3(vgs, vds, frequency, _temperature.Temperature);
                        return Ssi;
                    }
                    else
                    {
                        T10 = ModelParameters.OxideTrapDensityA
                            * 8.62e-5 * _temperature.Temperature;
                        T11 = Param.BSIM3v1weff * Parameters.M * Param.BSIM3v1leff
                            * Math.Pow(frequency, ModelParameters.Ef)
                            * 4.0e36;
                        Swi = T10 / T11 * this._cd * Parameters.M
                            * this._cd * Parameters.M;
                        Slimit = StrongInversionNoiseEval_b3(this._von + 0.1, vds, frequency, _temperature.Temperature);
                        T1 = Swi + Slimit;
                        if (T1 > 0.0)
                            return (Slimit * Swi) / T1;
                        else
                            return 0.0;
                    }
            }
            return 0.0;
        }

        private double StrongInversionNoiseEval_b3(double vgs, double vds, double freq, double temp)
        {
            double cd, esat, DelClm, EffFreq, N0, Nl, Vgst;
            double T0, T1, T2, T3, T4, T5, T6, T7, T8, T9, Ssi;

            cd = Math.Abs(this._cd) * Parameters.M;
            if (vds > this._vdsat)
            {
                esat = 2.0 * Param.BSIM3v1vsattemp / this._ueff;
                T0 = ((((vds - this._vdsat) / Param.BSIM3v1litl) + ModelParameters.Em)
                   / esat);
                DelClm = Param.BSIM3v1litl * Math.Log(Math.Max(T0, 1e-38));
            }
            else
                DelClm = 0.0;
            EffFreq = Math.Pow(freq, ModelParameters.Ef);
            T1 = Constants.Charge * Constants.Charge * 8.62e-5 * cd * temp * this._ueff;
            T2 = 1.0e8 * EffFreq * ModelTemperature.Cox
               * Param.BSIM3v1leff * Param.BSIM3v1leff;
            Vgst = vgs - this._von;
            N0 = ModelTemperature.Cox * Vgst / Constants.Charge;
            if (N0 < 0.0)
                N0 = 0.0;
            Nl = ModelTemperature.Cox * (Vgst - Math.Min(vds, this._vdsat)) / Constants.Charge;
            if (Nl < 0.0)
                Nl = 0.0;

            T3 = ModelParameters.OxideTrapDensityA
               * Math.Log(Math.Max(((N0 + 2.0e14) / (Nl + 2.0e14)), 1e-38));
            T4 = ModelParameters.OxideTrapDensityB * (N0 - Nl);
            T5 = ModelParameters.OxideTrapDensityC * 0.5 * (N0 * N0 - Nl * Nl);

            T6 = 8.62e-5 * temp * cd * cd;
            T7 = 1.0e8 * EffFreq * Param.BSIM3v1leff
               * Param.BSIM3v1leff * Param.BSIM3v1weff * Parameters.M;
            T8 = ModelParameters.OxideTrapDensityA + ModelParameters.OxideTrapDensityB * Nl
               + ModelParameters.OxideTrapDensityC * Nl * Nl;
            T9 = (Nl + 2.0e14) * (Nl + 2.0e14);

            Ssi = T1 / T2 * (T3 + T4 + T5) + T6 / T7 * DelClm * T8 / T9;
            return Ssi;
        }
    }
}
