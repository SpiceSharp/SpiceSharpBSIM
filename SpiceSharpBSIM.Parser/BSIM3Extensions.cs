using System;
using SpiceSharp.Components;
using SpiceSharpParser;
using v0 = SpiceSharpBSIM.Components.Semiconductors.BSIM.BSIM3v0Behaviors;
using v1 = SpiceSharpBSIM.Components.Semiconductors.BSIM.BSIM3v1Behaviors;
using v2 = SpiceSharpBSIM.Components.Semiconductors.BSIM.BSIM3v2Behaviors;
using v3 = SpiceSharpBSIM.Components.Semiconductors.BSIM.BSIM3Behaviors;

namespace SpiceSharpBSIM.Parser;

/// <summary>
/// A helper class that can extend Spice#.Parser with BSIM3 models.
/// </summary>
public static class BSIM3Extensions
{
    /// <summary>
    /// Extends a <see cref="SpiceSharpReader"/> with the BSIM3 models.
    /// </summary>
    /// <remarks>
    /// The "version" parameter of the model decides between BSIM3v3.0, 3.1, 3.2 and 3.3 (default).
    /// Models "name.1", "name.2", etc. are chosen based on their lmin, lmax, wmin and wmax parameters
    /// for transistors that use the model "name".
    /// </remarks>
    /// <param name="reader">The reader.</param>
    /// <param name="levels">The levels. If none are specified, levels 8 and 49 are used.</param>
    public static void UseBSIM3(this SpiceSharpReader reader, params int[] levels)
    {
        var models = reader.GetBSIMModelGenerator();
        foreach (int level in levels.Length > 0 ? levels : [8, 49])
            models.AddVersionedLevel(level, SelectVersion);

        var mosfets = reader.GetBSIMGenerator();
        mosfets.AddBinnedMosfet<BSIM3v0Model>(name => new BSIM3v0(name));
        mosfets.AddBinnedMosfet<BSIM3v1Model>(name => new BSIM3v1(name));
        mosfets.AddBinnedMosfet<BSIM3v2Model>(name => new BSIM3v2(name));
        mosfets.AddBinnedMosfet<BSIM3Model>(name => new BSIM3(name));
    }

    private static BSIMModelVersion SelectVersion(string version)
    {
        if (version == null || version.StartsWith("3.3", StringComparison.Ordinal))
            return BSIMModelVersion.For<BSIM3Model, v3.ModelParameters>(name => new BSIM3Model(name), true);
        if (version.StartsWith("3.2", StringComparison.Ordinal))
            return BSIMModelVersion.For<BSIM3v2Model, v2.ModelParameters>(name => new BSIM3v2Model(name), true);
        if (version.StartsWith("3.1", StringComparison.Ordinal))
            return BSIMModelVersion.For<BSIM3v1Model, v1.ModelParameters>(name => new BSIM3v1Model(name), false);
        if (version.StartsWith("3.0", StringComparison.Ordinal))
            return BSIMModelVersion.For<BSIM3v0Model, v0.ModelParameters>(name => new BSIM3v0Model(name), false);
        return null;
    }
}
