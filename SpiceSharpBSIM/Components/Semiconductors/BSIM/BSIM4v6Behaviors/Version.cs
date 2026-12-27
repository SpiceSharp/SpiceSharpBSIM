namespace SpiceSharpBSIM.Components.Semiconductors.BSIM.BSIM4v6Behaviors
{
    /// <summary>
    /// The supported patch versions for BSIM4.6
    /// </summary>
    public enum Version : int
    {
        BSIM4v46V460,
        BSIM4v46V461,
        BSIM4v46V462,
        BSIM4v46V463,
        BSIM4v46V464,
        BSIM4v46V465,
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
                case "4.6.0":
                case "4.60":
                    version = Version.BSIM4v46V460;
                    return true;

                case "4.6.1":
                case "4.61":
                    version = Version.BSIM4v46V461;
                    return true;

                case "4.6.2":
                case "4.62":
                    version = Version.BSIM4v46V462;
                    return true;

                case "4.6.3":
                case "4.63":
                    version = Version.BSIM4v46V463;
                    return true;

                case "4.6.4":
                case "4.64":
                    version = Version.BSIM4v46V464;
                    return true;

                // The latest version is also used if there is no patch version
                case null:
                case "4.6":
                case "4.6.5":
                case "4.65":
                    version = Version.BSIM4v46V465;
                    return true;

                default:
                    version = Version.BSIM4v46V465;
                    return false;
            }
        }
    }
}
