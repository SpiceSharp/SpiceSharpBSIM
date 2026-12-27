namespace SpiceSharpBSIM.Components.Semiconductors.BSIM
{
    /// <summary>
    /// The noise sources of a BSIM4 transistor, except for the flicker noise.
    /// </summary>
    /// <remarks>
    /// Thermal noise sources are described by the conductance that has the same noise, shot noise sources by their current.
    /// </remarks>
    internal struct BSIM4NoiseSources
    {
        /// <summary>
        /// The conductance of the series resistances.
        /// </summary>
        public double Rd, Rs, Rg;

        /// <summary>
        /// The conductance of the bulk resistances.
        /// </summary>
        public double Rbps, Rbpd, Rbpb, Rbsb, Rbdb;

        /// <summary>
        /// The conductance for the channel noise that is not correlated with the gate noise.
        /// </summary>
        public double Channel;

        /// <summary>
        /// The conductance for the channel noise that is correlated with the gate noise.
        /// </summary>
        public double CorrelatedChannel;

        /// <summary>
        /// The conductance for the induced gate noise far above <c>1/(2*pi*tau)</c>, with tau the transit time.
        /// </summary>
        public double InducedGate;

        /// <summary>
        /// The time constant of the induced gate noise.
        /// </summary>
        public double TransitTime;

        /// <summary>
        /// The tunneling currents.
        /// </summary>
        public double Igs, Igd, Igb;
    }
}
