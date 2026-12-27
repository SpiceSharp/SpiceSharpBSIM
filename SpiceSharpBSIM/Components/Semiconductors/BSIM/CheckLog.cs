using SpiceSharp;
using System;
using System.Collections.Generic;
using System.IO;

namespace SpiceSharpBSIM.Components.Semiconductors.BSIM
{
    /// <summary>
    /// Helper methods for writing the results of a parameter check to a file.
    /// </summary>
    internal static class CheckLog
    {
        /// <summary>
        /// Writes the results of a parameter check. The log is only informative, so if the file is not
        /// available (for example, because another simulation is using it), then only a warning is given.
        /// </summary>
        /// <param name="sender">The object that checked the parameters.</param>
        /// <param name="path">The path to the file.</param>
        /// <param name="lines">The lines that need to be written.</param>
        public static void Write(object sender, string path, IEnumerable<string> lines)
        {
            try
            {
                File.WriteAllLines(path, lines);
            }
            catch (Exception ex) when (ex is IOException || ex is UnauthorizedAccessException)
            {
                SpiceSharpWarning.Warning(sender, "Could not write the parameter check to '{0}': {1}".FormatString(path, ex.Message));
            }
        }
    }
}
