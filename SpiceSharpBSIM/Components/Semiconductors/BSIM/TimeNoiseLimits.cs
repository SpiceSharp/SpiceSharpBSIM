using SpiceSharp;
using SpiceSharp.Simulations;

namespace SpiceSharpBSIM.Components.Semiconductors.BSIM
{
    /// <summary>
    /// Limits that are needed for noise in the time domain, but not for a small-signal noise analysis.
    /// </summary>
    internal static class TimeNoiseLimits
    {
        /// <summary>
        /// Makes sure that a noise density is valid.
        /// </summary>
        /// <param name="value">The value that is proportional to the noise density.</param>
        /// <returns>The value, or 0 if it is negative or not a number.</returns>
        /// <remarks>
        /// Some versions of the models can lead to negative densities. These can still be added to other densities for a
        /// small-signal analysis, but there is no current with such a density.
        /// </remarks>
        public static double Positive(double value) => value > 0.0 ? value : 0.0;

        /// <summary>
        /// Gets the maximum partition noise for BSIM4 with <c>tnoimod=1</c>.
        /// </summary>
        /// <param name="state">The transient noise simulation state.</param>
        /// <param name="temperature">The temperature.</param>
        /// <returns>The maximum, relative to the channel conductance.</returns>
        /// <remarks>
        /// The RMS value of the voltage in series with the source, <c>sqrt(4*k*T*maximum*bandwidth)</c>, is limited to a tenth of
        /// the thermal voltage. The transistor then behaves linearly for the noise, which the model relies on.
        /// </remarks>
        public static double GetPartitionLimit(ITimeNoiseSimulationState state, double temperature)
        {
            double vt = 0.1 * Constants.KOverQ * temperature;
            double bandwidth = state.AmplitudeScale * state.AmplitudeScale;
            return vt * vt / (4.0 * Constants.Boltzmann * temperature * bandwidth);
        }
    }
}
