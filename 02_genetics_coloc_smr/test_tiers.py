"""Small numerical checks for the SMR input and reporting conventions."""
import unittest

import pandas as pd

from build_tier_list import assign_tiers


class TierTests(unittest.TestCase):
    def test_bh_before_reporting_bound(self):
        data = pd.DataFrame(dict(omic_type="metabolomics", trait="HDL",
                                 feature=["X", "Y", "Z"], chrom=1, pos=[1, 2, 3],
                                 pp_h4=.9, smr_p=[0., .01, .4], heidi_p=.1))
        clinical = data[["omic_type", "trait", "feature"]].assign(q=.02)
        leads, _ = assign_tiers(data, clinical)
        q = leads.set_index("feature").smr_q
        self.assertEqual(q["X"], 1e-300)
        self.assertAlmostEqual(q["Y"], .015)
        self.assertAlmostEqual(q["Z"], .4)


if __name__ == "__main__":
    unittest.main()
