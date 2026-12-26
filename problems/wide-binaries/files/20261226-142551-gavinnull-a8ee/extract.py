"""Extract the few columns needed from the El-Badry+2021 eDR3 catalogs into a small npz."""
import sys, numpy as np
from astropy.io import fits

want = ["source_id1", "source_id2", "sep_AU", "pairdistance",
        "parallax_over_error1", "parallax_over_error2", "ruwe1", "ruwe2",
        "astrometric_params_solved1", "astrometric_params_solved2",
        "ra1", "dec1", "parallax1", "parallax2"]
tabs = {"main": "all_columns_catalog.fits.gz", "shift": "all_columns_catalog_shift.fits.gz"}
for tag in sys.argv[1:]:
    name = tabs[tag]
    with fits.open(name) as h:
        d = h[1].data
        cols = d.columns.names
        print(tag, len(d), len(cols))
        print([c for c in cols if any(k in c.lower() for k in ("sep", "dist", "solved", "ruwe", "over_error", "source_id"))])
        out = {c: np.asarray(d[c]) for c in want if c in cols}
        print("missing", [c for c in want if c not in cols])
    np.savez(tag + ".npz", **out)
