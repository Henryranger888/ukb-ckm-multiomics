"""Synthetic in-memory tests. No source records or local study paths are used."""
import unittest

import numpy as np
import pandas as pd

from ukb_t2dm import check_for_reporting, PC, checked_first_occurrence, clinical_dates, derive, panel_data


class TestDiabetes(unittest.TestCase):
    def setUp(self):
        self.base = pd.DataFrame({
            "eid": range(1, 13), "baseline_date": "2012-01-01",
            "visit_date_i1": "2017-01-01", "death_date": [None] * 12,
            "dm_doctor_i0": 0, "hba1c_i0": 39, "hba1c_i1": 37,
            "med6153_i0": [[] for _ in range(12)], "med6177_i0": [None] * 12,
        })
        self.base.loc[1, "dm_doctor_i0"] = 1
        self.base.loc[2, "hba1c_i0"] = 48
        self.base.at[3, "med6153_i0"] = [3, 4]
        self.base.at[4, "med6177_i0"] = [3]
        self.base.loc[[6, 7], "hba1c_i1"] = 48
        self.base.loc[8, "death_date"] = "2018-01-01"
        self.base.loc[10, "death_date"] = "2015-01-01"
        self.fo = pd.DataFrame({
            "eid": range(1, 13),
            "p130708": ["2012-01-01"] + [None] * 5 + ["2016-02-03", "2018-05-14",
                        None, None, "2016-02-03", None],
            "p130709": [30] + [None] * 5 + [40, 40, None, None, 40, None],
        })
        self.reference = self.fo[["p130708", "p130709"]].iloc[::-1].copy()
        h = pd.DataFrame({"eid": [6, 7, 8, 10, 12],
                          "epistart": ["2011-10-01", "2015-01-01", "2021-01-01",
                                       "2014-05-01", "2018-05-01"],
                          "diag_icd10": ["E10", "E110", "E11", "E10", "E13"]})
        g = pd.DataFrame({"eid": [7, 12, 12], "event_dt": ["2020-02-02", "2016-01-01", "1949-04-04"],
                          "read_3": ["C10E.", "C10F.", "C10F."]})
        self.dx = clinical_dates(h, g)
        self.cohort, self.stats = derive(self.base, self.fo.iloc[::-1], self.reference, self.dx)

    def test_reporting_checks(self):
        with self.assertRaisesRegex(ValueError, "direct"):
            check_for_reporting(self.stats)
        with self.assertRaisesRegex(ValueError, "events_after_death"):
            check_for_reporting(self.stats, direct_key_confirmed=True)

    def test_exclusions_and_clinical_priority(self):
        y = self.cohort.set_index("eid")
        self.assertEqual(set(y.index), set(map(str, range(7, 13))))
        self.assertEqual(self.stats["prevalent_first_only"], 1)
        self.assertEqual(self.stats["events"], 4)
        # Earliest among clinical codes, E11 and repeat HbA1c. A later E10 alone is not incident.
        self.assertEqual(y.event.to_list(), [1, 1, 0, 0, 1, 1])
        expected = pd.to_datetime(["2015-01-01", "2017-01-01", "2018-01-01",
                                   "2023-12-31", "2016-02-03", "2016-01-01"])
        np.testing.assert_allclose(y.follow_up_years, (expected - pd.Timestamp("2012-01-01")).days / 365.25)
        self.assertEqual(self.stats["events_after_death"], 1)

    def test_order_invariance(self):
        a, b = derive(self.base.iloc[::-1], self.fo, self.reference.iloc[::-1], self.dx.iloc[::-1])
        pd.testing.assert_frame_equal(a.set_index("eid").sort_index(),
                                      self.cohort.set_index("eid").sort_index())
        self.assertEqual(self.stats, b)

    def test_direct_key_with_date_alone(self):
        x = self.fo.drop(columns="p130709").copy()
        x["p130708"] = pd.to_datetime(x.p130708).astype("datetime64[us]")
        a, b = derive(self.base, x, self.reference, self.dx)
        pd.testing.assert_frame_equal(a, self.cohort)
        self.assertEqual(b, self.stats)
        with self.assertRaises(ValueError):
            checked_first_occurrence(self.base, x.assign(p130708=20011231), self.reference)
        with self.assertRaises(ValueError):
            checked_first_occurrence(self.base, self.fo, self.reference.assign(
                p130709=self.reference.p130709.replace(30, 50)))

    def test_reject_bad_keys_and_releases(self):
        for f in (self.fo.iloc[:-1], self.fo.drop(columns="eid"),
                  pd.concat([self.fo, self.fo.iloc[[0]]]),
                  self.fo.assign(p130708="2014-01-01"),
                  self.fo.assign(eid=list(range(2,14)))):
            with self.assertRaises(ValueError):
                checked_first_occurrence(self.base, f, self.reference)
        f = self.fo.copy()
        f.loc[0, "p130708"] = "2013-02-01"
        with self.assertRaises(ValueError):
            checked_first_occurrence(self.base, f, self.reference)

    def test_smoking(self):
        x = pd.DataFrame({"eid": range(7, 13), "sex": 0, "age_at_baseline": 52,
                          "smoking_status": [0, 1, 2, -3, None, 0],
                          **{name: 0.0 for name in PC}})
        markers = pd.DataFrame({"eid": range(7, 13), "marker": range(6)})
        d, controls = panel_data(self.cohort, x, markers.iloc[::-1], ["marker"], "olink")
        self.assertEqual(len(d), 5)
        self.assertEqual(d.index[d.declined.eq(1)].tolist(), ["10"])
        self.assertEqual(d.index[d.current.eq(1)].tolist(), ["9"])
        self.assertEqual(d.index[d.former.eq(1)].tolist(), ["8"])
        self.assertIn("declined", controls)
        n, controls = panel_data(self.cohort, x.drop(columns="smoking_status"), markers, ["marker"], "nmr")
        self.assertEqual(len(n), 6)
        self.assertEqual(controls, ["sex", "age_at_baseline"] + PC)
        self.assertEqual(n.loc["11", "event"], 1)


if __name__ == "__main__":
    unittest.main()
