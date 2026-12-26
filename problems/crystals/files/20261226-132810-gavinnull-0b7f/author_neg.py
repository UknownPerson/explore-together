"""Negative controls on the author's certificate code (run inside a copy of their directory)."""
import centers
from centers import A
import support
from geometry import forms


def expect_fail(label, fn):
    try:
        fn()
    except ArithmeticError as exc:
        print("rejected as expected:", label, "->", exc)
    else:
        print("NOT rejected:", label)


# 1. perturb the HCP Newton trial by 1e-12 in one gap: gradient residual must exceed 1e-39
t = list(centers.trials["hcp"])
centers.trials["hcp"] = [t[0], str(A(t[1]) + A("1e-12"))]
centers.center.cache_clear()
expect_fail("hcp trial gap +1e-12", lambda: centers.center("hcp"))
centers.trials["hcp"] = t
centers.center.cache_clear()

# 2. raise the finite-form floors just above my computed lambda_min
groups, _ = support.blocks("hcp")
expect_fail("hcp floor 2.44", lambda: [support.positive(support.form_matrix(groups, H, 2), A("2.44"))
                                       for H in forms(2)])
groups, _ = support.blocks("fcc")
expect_fail("fcc floor 0.74", lambda: [support.positive(support.form_matrix(groups, H, 1), A(".74"))
                                       for H in forms(4)])
# 3. scale-free with d=0.06
expect_fail("scale_free d=6%", lambda: support.scale_free(".06", ".11", "1.057"))
