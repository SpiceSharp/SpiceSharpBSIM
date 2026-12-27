using SpiceSharp.Simulations;
using System;

namespace SpiceSharpBSIM.Components.Semiconductors.BSIM.BSIM2Behaviors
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
            => 2.0 / 3.0 * Math.Abs(Gm * Parameters.Multiplier);

        /// <summary>
        /// Computes the density of the flicker noise between the internal drain and source nodes.
        /// </summary>
        /// <param name="frequency">The frequency. The density is proportional to <c>1/f</c>.</param>
        /// <returns>The one-sided noise density in A^2/Hz.</returns>
        private protected double GetFlickerNoise(double frequency)
            => ModelParameters.FNcoef * Parameters.Multiplier *
                 Math.Exp(ModelParameters.FNexp *
                 Math.Log(Math.Max(Math.Abs(Cd), 1e-38))) /
                 (frequency *
                 (Parameters.Width - ModelParameters.DeltaW * 1e-6) *
                 (Parameters.Length - ModelParameters.DeltaL * 1e-6) *
                 ModelTemperature.Cox * ModelTemperature.Cox);
    }
}
