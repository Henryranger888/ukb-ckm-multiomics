"""Check the harmonized Visit 5 smoking contrasts on synthetic inputs."""
import sys
import unittest
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from aric import validate


class ARICSmoking(unittest.TestCase):
    def test_raw_codes(self):
        raw = pd.Series([1, 2, 3, 4, np.nan])
        np.testing.assert_allclose(validate.visit5_smoking(raw), [2, 1, 0, np.nan, np.nan])
        with self.assertRaisesRegex(ValueError, "Unexpected Visit 5"):
            validate.visit5_smoking(pd.Series([0, 1, 2]))
        with self.assertRaisesRegex(ValueError, "disagree"):
            validate.validate(pd.DataFrame(dict(CIGT52=[3], smoking=[2])), pd.DataFrame())

    def test_design(self):
        x = pd.DataFrame(dict(smoking=[0, 1, 2], male=[0, 0, 1], age=[71, 77, 75],
                              capped=[-1., 0., 1.], protein=[-1., 0., 1.],
                              center=["F", "J", "F"], race=["W", "B", "W"]))
        for key in validate.PCS:
            x[key] = [-1., 0., 1.]
        for trait in set(validate.RAW) | validate.EVENTS | {"slope"}:
            for model in ("full", "subset", "pc"):
                for archived in (False, True):
                    design = validate.design(x, ["male", "age", "smoking"], trait,
                                             model, archived_smoking=archived)
                    self.assertEqual(design.columns[-1], "protein")
                    if archived and trait not in ("hdl", "tg"):
                        self.assertEqual(design.smoking.tolist(), [0, 1, 2])
                    else:
                        self.assertNotIn("smoking", design)
                        self.assertEqual(design.current.tolist(), [0., 0., 1.])
                        self.assertEqual(design.former.tolist(), [0., 1., 0.])

    def test_unknown(self):
        frame = pd.DataFrame(dict(male=[0, 0, 1, 1], age=[70, 73, 74, 75],
                                  smoking=[0, 1, 2, np.nan], hdl_mg_dl=[50, 45, 60, 70],
                                  race=["W", "B", "W", "W"], center=["F", "J", "F", "J"]))
        frame[validate.ASSAYS["NCAN"]] = [0., 1., 3., 5.]
        selected, _ = validate.prepare(frame, "NCAN", "hdl")
        self.assertEqual(selected.index.tolist(), [0, 1, 2])
        frame.loc[3, "smoking"] = 4
        with self.assertRaisesRegex(ValueError, "smoking status"):
            validate.validate(frame, pd.DataFrame())
