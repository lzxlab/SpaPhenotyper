"""Test label fusion without downloading model weights."""
import sys
import unittest
from pathlib import Path
import pandas as pd
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from run_kongnet_dual import build_anchored_table

def detections(x, labels):
    return pd.DataFrame(dict(annotation_id=range(len(x)), x=x, y=0.,
                             raw_type=labels, probability=0.95))

class Matching(unittest.TestCase):
    def test_inclusive_radius_and_cell_types(self):
        a = detections([0,40,80,120,160], ["Inflammatory"]*3+["Neoplastic","Connective"])
        b = detections([10,40,91,120], ["Plasma","Lymphocyte","Plasma","Lymphocyte"])
        out = build_anchored_table(a,b,0.5,5.,5.,True,"lymphoid_positive")
        self.assertEqual(out.final_cell_group.tolist(),
                         ["lymphocyte","lymphocyte","other_immune","tumor","caf_like_stroma"])
        self.assertEqual(out.x.tolist(),a.x.tolist())
        self.assertEqual(out.inflammatory_refined_subtype.iloc[0],"Plasma")

    def test_candidate_pool_and_reciprocity(self):
        a = detections([0,3,5], ["Inflammatory"]*3)
        b = detections([0,3], ["Epithelial","Lymphocyte"])
        for mode, labels in [
            ("lymphoid_positive", ["lymphocyte"]*3),
            ("overall_mutual", ["other_immune","lymphocyte","other_immune"])]:
            out = build_anchored_table(a,b,0.25,4,5,True,mode)
            self.assertEqual(out.final_cell_group.tolist(),labels)

if __name__ == "__main__":
    unittest.main()
