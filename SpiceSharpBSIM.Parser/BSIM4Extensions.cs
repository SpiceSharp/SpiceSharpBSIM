using System;
using System.Linq;
using SpiceSharp.Components;
using SpiceSharpParser;
using v5 = SpiceSharpBSIM.Components.Semiconductors.BSIM.BSIM4v5Behaviors;
using v6 = SpiceSharpBSIM.Components.Semiconductors.BSIM.BSIM4v6Behaviors;
using v7 = SpiceSharpBSIM.Components.Semiconductors.BSIM.BSIM4v7Behaviors;
using v8 = SpiceSharpBSIM.Components.Semiconductors.BSIM.BSIM4Behaviors;

namespace SpiceSharpBSIM.Parser;

/// <summary>
/// A helper class that can extend Spice#.Parser with BSIM4 models.
/// </summary>
public static class BSIM4Extensions
{
    private static readonly string[] _olderVersions = ["4.0", "4.1", "4.2", "4.3", "4.4"];

    /// <summary>
    /// Extends a <see cref="SpiceSharpReader"/> with the BSIM4 models.
    /// </summary>
    /// <remarks>
    /// The "version" parameter of the model decides between BSIM4.5, BSIM4.6, BSIM4.7 and BSIM4.8 (default).
    /// BSIM4.5 is also used for older versions, which adds a warning to the validation results.
    /// BSIM4.8 also supports its patch versions (4.8.0, 4.8.1, 4.8.2 and 4.8.3), and uses 4.8.3 if there is none.
    /// BSIM4.6 also supports its patch versions (4.6.0 to 4.6.5), and uses 4.6.5 if there is none.
    /// Models "name.1", "name.2", etc. are chosen based on their lmin, lmax, wmin and wmax parameters
    /// for transistors that use the model "name".
    /// </remarks>
    /// <param name="reader">The reader.</param>
    /// <param name="widthPerFinger">
    /// If <c>true</c>, the width is divided by the number of fingers (nf) when comparing to wmin and wmax. This is what
    /// HSPICE does, and it is also the width that the BSIM4 equations use. If <c>false</c>, the total width is used, which
    /// is the default for ngspice. The wnflag parameter of a transistor has priority.
    /// </param>
    /// <param name="levels">The levels. If none are specified, levels 14 and 54 are used.</param>
    public static void UseBSIM4(this SpiceSharpReader reader, bool widthPerFinger = true, params int[] levels)
    {
        var models = reader.GetBSIMModelGenerator();
        foreach (int level in levels.Length > 0 ? levels : [14, 54])
            models.AddVersionedLevel(level, SelectVersion);

        var mosfets = reader.GetBSIMGenerator();
        mosfets.AddBinnedMosfet<BSIM4v5Model>(name => new BSIM4v5(name), widthPerFinger);
        mosfets.AddBinnedMosfet<BSIM4v6Model>(name => new BSIM4v6(name), widthPerFinger);
        mosfets.AddBinnedMosfet<BSIM4v7Model>(name => new BSIM4v7(name), widthPerFinger);
        mosfets.AddBinnedMosfet<BSIM4Model>(name => new BSIM4(name), widthPerFinger);
    }

    private static BSIMModelVersion SelectVersion(string version)
    {
        if (version == null || version.StartsWith("4.8", StringComparison.Ordinal))
            return BSIMModelVersion.For<BSIM4Model, v8.ModelParameters>(name => new BSIM4Model(name), true);
        if (version.StartsWith("4.7", StringComparison.Ordinal))
            return BSIMModelVersion.For<BSIM4v7Model, v7.ModelParameters>(name => new BSIM4v7Model(name), true);
        if (version.StartsWith("4.6", StringComparison.Ordinal))
            return BSIMModelVersion.For<BSIM4v6Model, v6.ModelParameters>(name => new BSIM4v6Model(name), true);
        if (version.StartsWith("4.5", StringComparison.Ordinal))
            return BSIMModelVersion.For<BSIM4v5Model, v5.ModelParameters>(name => new BSIM4v5Model(name), true);
        if (_olderVersions.Any(v => version.StartsWith(v, StringComparison.Ordinal)))
            return BSIMModelVersion.For<BSIM4v5Model, v5.ModelParameters>(name => new BSIM4v5Model(name), false, "BSIM4.5");
        return null;
    }
}
