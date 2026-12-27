namespace SpiceSharpBSIM.Components.Semiconductors.BSIM.BSIM4Behaviors
{
    /// <summary>
    /// The supported versions for BSIM4
    /// </summary>
    public enum Version : int
    {
        BSIM4v48V480,
        BSIM4v48V481,
        BSIM4v48V482,
        BSIM4v48V483,
    }

    /// <summary>
    /// Helper methods for a <see cref="Version"/>.
    /// </summary>
    internal static class VersionHelper
    {
        /// <summary>
        /// Gets the version for the "version" parameter of a model.
        /// </summary>
        /// <param name="value">The parameter value, or <c>null</c> if it was not specified.</param>
        /// <param name="version">The version. This is the latest version if the value is not recognized.</param>
        /// <returns>
        /// Returns <c>true</c> if the value is a supported version; otherwise, <c>false</c>.
        /// </returns>
        public static bool TryParse(string value, out Version version)
        {
            switch (value)
            {
                case "4.8.0":
                case "4.80":
                    version = Version.BSIM4v48V480;
                    return true;

                case "4.8.1":
                case "4.81":
                    version = Version.BSIM4v48V481;
                    return true;

                case "4.8.2":
                case "4.82":
                    version = Version.BSIM4v48V482;
                    return true;

                // The latest version is also used if there is no patch version
                case null:
                case "4.8":
                case "4.8.3":
                case "4.83":
                    version = Version.BSIM4v48V483;
                    return true;

                default:
                    version = Version.BSIM4v48V483;
                    return false;
            }
        }
    }
}
