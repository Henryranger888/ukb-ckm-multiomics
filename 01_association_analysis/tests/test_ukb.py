"""Small synthetic cohorts for the UKB model and outcome interfaces."""

from pathlib import Path
import sys
import shutil
import unittest

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import cad
import sensitivity
import ukb_models as models
from kidney import ukb_kidney as kidney


def clinical_frame(n=5):
    rng = np.random.default_rng(27)
    df = pd.DataFrame(rng.normal(size=(n, 12)), columns=models.BASE)
    df["sex"] = np.arange(n) % 2
    df["age_at_baseline"] += 55
    df["smoking_status"] = np.resize([0, 1, 2, -3, np.nan], n)
    for trait in models.NONRENAL:
        df[trait + "_baseline"] = rng.uniform(1, 4, n)
    df["baseline_lipid_lowering_drug"] = df["baseline_bp_lowering_drug"] = df.sex
    df["baseline_egfr"] = 65
    df["uacr_mg_g_i0"] = 10
    df["slope"] = rng.normal(size=n)
    df["event"] = rng.binomial(1, 0.35, n)
    df["days"] = rng.integers(1, 30, n)
    df["marker"] = rng.normal(size=n)
    return df


class Models(unittest.TestCase):
    def test_smoking_and_missing_values(self):
        df = clinical_frame()
        original = df.copy()
        for trait in models.LINEAR + models.COX:
            olink, cov = models.prepare(df, "olink", trait)
            self.assertEqual(list(olink.index), [0, 1, 2, 3])
            self.assertNotIn("smoking_status", cov)
            self.assertTrue(set(models.BASE).issubset(cov))
            np.testing.assert_array_equal(olink[list(models.SMOKING)], np.vstack([np.zeros(3), np.eye(3)]))
            for data in (df, df.drop(columns="smoking_status")):
                nmr, cov = models.prepare(data, "nmr", trait)
                self.assertEqual(len(nmr), len(df))
                self.assertFalse(set(cov).intersection(models.SMOKING))
        pd.testing.assert_frame_equal(df, original)
        df.loc[0, "smoking_status"] = 9
        with self.assertRaises(ValueError):
            models.prepare(df, "olink", "bmi")

    def test_known_smoking_only(self):
        df = clinical_frame(50)
        known = df[df.smoking_status.isin([0, 1, 2])]
        for trait in models.LINEAR + models.COX:
            frame, cov = models.prepare(known, "olink", trait)
            self.assertEqual(len(frame), 30)
            self.assertIn("current", cov)
            self.assertIn("former", cov)
            self.assertNotIn("declined", cov)

    def test_medication_adjustments_and_renal_covariates(self):
        df = clinical_frame()
        for trait, expected in [("ldl", df.ldl_baseline / 0.7), ("sbp", df.sbp_baseline + 15),
                                ("dbp", df.dbp_baseline + 10)]:
            result, _ = models.prepare(df, "nmr", trait)
            self.assertEqual(result.loc[0, "_outcome"], df.loc[0, trait + "_baseline"])
            self.assertEqual(result.loc[1, "_outcome"], expected[1])
        df.loc[0, "baseline_egfr"] = np.nan
        df.loc[1, "baseline_egfr"] = 59
        df.loc[2, "uacr_mg_g_i0"] = 30
        df.loc[3, "uacr_mg_g_i0"] = np.nan
        self.assertEqual(list(models.prepare(df, "nmr", "kidney_no_ckd")[0].index), [4])
        for trait, extra in [("egfr", [models.UACR]), ("uacr", [models.GFR]),
                             ("slope", [models.UACR]), ("kidney_event", [models.UACR, models.GFR])]:
            self.assertEqual(models.prepare(df, "nmr", trait)[1], models.BASE + extra)
        matched, unadjusted = models.prepare(df, "olink", "cad_egfr_subset")
        adjusted, cov = models.prepare(df, "olink", "cad_egfr")
        self.assertTrue(matched.index.equals(adjusted.index))
        self.assertNotIn(0, matched.index)
        self.assertEqual(cov, unadjusted + [models.GFR])

    def test_scaling_and_unpenalized_cox(self):
        df = clinical_frame(300)
        for panel in models.PANELS:
            for trait in ("bmi", "ldl", "cad"):
                a = models.run(df, ["marker"], panel, trait).iloc[0]
                self.assertEqual(a["n"], 240 if panel == "olink" else 300)
                self.assertAlmostEqual(a.p, a.q)
                if trait == "cad":
                    self.assertAlmostEqual(a.hr, np.exp(a.beta))
                else:
                    new = df.copy()
                    new[trait + "_baseline"] *= 2
                    b = models.run(new, ["marker"], panel, trait).iloc[0]
                    factor = 1 if (panel, trait) == ("olink", "bmi") else 2
                    self.assertAlmostEqual(a.beta * factor, b.beta)


    def test_fast_minimum(self):
        data = clinical_frame(102)
        data.loc[:2, "marker"] = np.nan
        with self.assertRaisesRegex(ValueError, "100 complete observations"):
            models.run(data, ["marker"], "olink", "bmi", fast=True)

    def test_link_statins_by_id(self):
        risk = pd.DataFrame({"eid": [1, 3, 2]})
        meds = pd.DataFrame({"eid": [2, 1], "a0": [0, 0], "a1": [1140861958, 0]})
        joined = sensitivity.link_statins(risk, meds)
        self.assertEqual(joined.eid.tolist(), [1, 3, 2])
        self.assertFalse(joined.statin.iloc[0])
        self.assertTrue(pd.isna(joined.statin.iloc[1]))
        self.assertTrue(joined.statin.iloc[2])
        with self.assertRaisesRegex(ValueError, "unique"):
            sensitivity.link_statins(risk, pd.concat([meds, meds]))

    def test_selected_ldl(self):
        df = clinical_frame(500)
        df["baseline_lipid_lowering_drug"] = np.arange(len(df)) % 3 == 0
        drugs = pd.DataFrame({"code": np.where(np.arange(len(df)) % 7 == 0, 1140861958, 0)})
        df["statin"] = sensitivity.statin_flag(drugs)
        results = sensitivity.untreated_ldl(df, ["marker"])
        primary = models.run(df, ["marker"], "olink", "ldl")
        self.assertAlmostEqual(results.beta.iloc[0], primary.beta.iloc[0])
        self.assertTrue(results.n.is_monotonic_decreasing)
        self.assertLess(results.n.iloc[2], results.n.iloc[1])

    @unittest.skipUnless(shutil.which("c++"), "C++ compiler required")
    def test_fast_vs_reference(self):
        df = clinical_frame(400)
        df["marker2"] = np.sin(df.index.to_numpy())
        for panel, trait in [("olink", "bmi"), ("olink", "ldl"), ("nmr", "slope"),
                             ("olink", "cad"), ("nmr", "cad")]:
            data = df.copy()
            if trait == "slope":
                data.loc[1, "marker"] = np.nan
            args = (data, ["marker", "marker2"], panel, trait)
            ref = models.run(*args).set_index("feature").sort_index()
            fast = models.run(*args, fast=True).set_index("feature").sort_index()
            np.testing.assert_allclose(ref.values, fast.values, atol=1e-7, rtol=1e-6)


class Coronary(unittest.TestCase):
    def test_cohort_and_calendar_rules(self):
        r = pd.DataFrame({"id": list("abcdefgh"), "baseline_date": pd.Timestamp("2022-01-01"),
                          "loss_date": pd.NaT, "death_date": pd.NaT,
                          "age": 56, "female": 1, "cr": 70, "cy": np.nan})
        r.loc[2, "death_date"] = pd.Timestamp("2022-01-15")
        r.loc[3, "loss_date"] = pd.Timestamp("2022-01-01")
        ep = pd.DataFrame({"id": list("abbcefg"), "ins_index": [1, 1, 2, 1, 1, 1, 1],
                           "epistart": ["2022-01-01", None, "2022-03-01", "2022-01-16",
                                        "2022-05-31", "2022-01-03", "2022-06-01"],
                           "admidate": [None, "2022-01-10", None, None, "2022-03-01", None, None]})
        dx = ep[["id", "ins_index"]].copy()
        dx["diag_icd10"] = ["I20", "I25.9", "I210", "I22", "I23", "I26", "I24"]
        out = cad.build(r, ep, pd.concat([dx, dx]))
        self.assertEqual(list(out.index), list("bcefgh"))
        self.assertEqual(out.days.tolist(), [9, 14, 150, 150, 150, 150])
        self.assertEqual(out.event.tolist(), [1, 0, 1, 0, 0, 0])
        self.assertTrue(out.baseline_egfr.notna().all())
        with self.assertRaises(ValueError):
            cad.build(r, ep.iloc[1:], dx)


def renal_inputs(n):
    b = pd.Timestamp("2010-01-01")
    base = pd.DataFrame({"id": np.arange(n), "baseline_date": b, "age": 50, "female": 1,
                         "cr": 70., "cy": 1., "alt": np.nan, "uacr_mg_g_i0": 10.,
                         "repeat_date": pd.NaT, "repeat_age": 54, "repeat_cr": np.nan,
                         "repeat_cy": np.nan, "repeat_alt": np.nan, "death_date": pd.NaT,
                         "loss_date": pd.NaT, "contact_date": b + pd.Timedelta(days=5)})
    gp = pd.DataFrame({"id": np.arange(n), "date": pd.Timestamp("2014-01-01"), "cr": 75.})
    return base, gp


class Kidney(unittest.TestCase):
    def test_narrow_codes_landmark_and_uacr(self):
        codes = ["N18.5", "Z94.0", "Z99.2", "T86.1", "XE0Jg", "4120120", "4108838",
                 "4335329", "F4104", "4300838", "T861", "Z992", "N180", "X30J0"]
        base, gp = renal_inputs(len(codes))
        base.loc[13, "uacr_mg_g_i0"] = np.nan
        base["uacr_mg_g_i1"] = 5
        dates = base.baseline_date + pd.to_timedelta([60] * 10 + [0, 30, 31, 60], unit="D")
        records = pd.DataFrame({"id": base.id, "date": dates, "code": codes})
        y, e = kidney.build(base, gp, records)
        self.assertEqual(list(e.index), list(range(10)) + [12])
        self.assertEqual(e.event.tolist(), [1] * 6 + [0] * 4 + [1])
        self.assertEqual(e.loc[12, "days"], 1)
        self.assertNotIn(13, y.index)
        self.assertEqual(kidney.build(base, gp, records, pre_filter=True)[1].loc[11, "days"], 0)
        self.assertEqual(e.loc[7, "days"], (pd.Timestamp("2020-01-01") - base.baseline_date[7]).days - 30)

    def test_repeat_ties_baseline_sources_and_decline(self):
        base, gp = renal_inputs(5)
        base.loc[0, ["repeat_date", "repeat_cr", "repeat_cy"]] = [gp.date[0], 200., 1.1]
        base.loc[1, ["cr", "alt"]] = [np.nan, 70.]
        gp.loc[1, "cr"] = 200.
        base.loc[2, "cr"] = np.nan
        base.loc[3, "loss_date"] = pd.Timestamp("2011-01-01")
        gp.loc[4, "date"] = pd.Timestamp("2012-12-31")
        records = pd.DataFrame({"id": [2], "date": [pd.Timestamp("2010-01-08")], "code": ["N185"]})
        gp.loc[len(gp)] = [2, pd.Timestamp("2010-01-10"), 70.]
        y, e = kidney.build(base, gp, records)
        self.assertEqual(y.index.tolist(), [0])
        self.assertTrue(y.loc[0, "combined_both"])
        self.assertEqual(e.event.to_dict(), {0: 1, 1: 1, 3: 0, 4: 0})
        self.assertEqual(e.loc[3, "days"], 335)

    def test_primary_care_and_baseline_urine(self):
        gp = pd.DataFrame({"id": 1, "date": pd.Timestamp("2014-01-01"),
                           "read_2": ["44J3.", None, None, None, None],
                           "read_3": [None, "XE2q5", ".44J3", "44J3.", "other"],
                           "value1": [50., np.nan, 80., 1600., 10.], "value2": [0, 60, 0, 70, 0]})
        self.assertEqual(kidney.primary_care_creatinine(gp).cr.iloc[0], 60.)
        ratio = kidney.baseline_uacr(pd.Series([np.nan, np.nan, 10.]),
                                     pd.Series(["<6.7", None, None]), pd.Series([10000, 10000, 0]))
        self.assertEqual(ratio[0], 5.93)
        self.assertTrue(ratio[1:].isna().all())


if __name__ == "__main__":
    unittest.main()
