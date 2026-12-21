"""Small synthetic checks: no study participants or resources are used."""
import csv
import json
import math
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/"reproduce"))
from _analysis_common import metrics, rows

class ReproductionTests(unittest.TestCase):
    def setUp(self):
        self.tmp=tempfile.TemporaryDirectory()
        self.d=Path(self.tmp.name)
    def tearDown(self):
        self.tmp.cleanup()
    def run_script(self, name, *args):
        return subprocess.run([sys.executable,str(ROOT/name),*map(str,args)],
                              cwd=ROOT,check=True,capture_output=True,text=True)
    def put(self,name,text):
        p=self.d/name;p.write_text(text);return p
    def test_lopo(self):
        out=self.d/"fit"
        self.run_script("reproduce/model_performance.py","--input",ROOT/"examples/calibration.tsv",
                        "--allow-custom-gradients","--families",3,"--out",out)
        m=json.loads((out/"model.json").read_text())
        self.assertEqual(m["N"],12)
        self.assertAlmostEqual(m["slope"]*m["plotting_B_slope"],1)
        self.assertEqual(len(list(rows(out/"LOPO_predictions.tsv"))),12)
        self.assertEqual(len(list(rows(out/"LOPO_coefficients.tsv"))),3)
    def test_metrics(self):
        data=[dict(MCC_pct=0,MCC_estimate_pct=0),dict(MCC_pct=10,MCC_estimate_pct=12)]
        m=metrics(data);self.assertEqual(m["BA_bias"],1);self.assertEqual(m["MAE"],1)
        self.assertAlmostEqual(m["RMSE"],math.sqrt(2))
        self.assertAlmostEqual(m["BA_upper"],1+1.96*math.sqrt(2))
    def test_external_and_cps(self):
        inp=ROOT/"examples/calibration.tsv";out=self.d/"ec"
        self.run_script("reproduce/external_contamination.py","--input",inp,"--families",3,
                        "--level-col","MCC_pct","--allow-custom-gradients","--out",out)
        self.assertEqual(int(next(rows(out/"EC_overall.tsv"))["N_valid"]),12)
        self.run_script("reproduce/cross_panel.py","--input",inp,"--families",3,
                        "--allow-custom-gradients","--out",self.d/"cps")
        r=list(rows(self.d/"cps/CPS_fixed_MS_predictions.tsv"))
        self.assertAlmostEqual(float(r[1]["MCC_estimate_pct"]),max(0,213.1139036283*float(r[1]["B_value"])-104.5345164420))
    def test_clinical(self):
        inp=self.put("clinical.tsv","sample_id\tMCC_estimate_pct\tCC\nD1\t0\t2\nD2\t1\t0\nD3\t10\t10\nD4\t\t0\n")
        out=self.d/"clinical"
        self.run_script("reproduce/clinical_summary.py","--input",inp,"--cc-col","CC","--out",out)
        c={x["group"]:int(x["N"]) for x in rows(out/"MCC_group_counts.tsv") if x["method"]=="B_value"}
        self.assertEqual(c,{"0":1,">0–<1":0,"1–<5":1,"5–<10":0,"≥10":1,"missing":1})
        self.assertEqual(sum(int(x["N"]) for x in rows(out/"joint_MCC_groups.tsv")),4)
        self.assertEqual(len(list(rows(out/"Figure4C_both_nonzero.tsv"))),1)
        self.assertEqual(len(list(rows(out/"Figure4D_zero_either.tsv"))),2)
    def test_regional_exclusion(self):
        loci=self.put("loci.tsv","chrom\tpos\tref\talt\tref_count\talt_count\n1\t100\tA\tT\t40\t60\n1\t101\tA\tC\t50\t50\n")
        mf=self.put("manifest.tsv","sample_id\tloci_tsv\nD1\tloci.tsv\n")
        regions=self.put("regions.tsv","sample_id\tchrom\tstart\tend\nD1\t1\t100\t100\nD1\t1\t99\t100\n")
        self.run_script("reproduce/regional_exclusion.py","--manifest",mf,"--regions",regions,"--out",self.d/"ex")
        r=next(rows(self.d/"ex/regional_exclusion.tsv"))
        self.assertEqual(int(r["MIL_excluded"]),1)
        self.assertAlmostEqual(float(r["B_after"]),.5)
        self.assertAlmostEqual(float(r["MCC_after_pct"]),max(0,213.1139036283*.5-104.5345164420))
        self.assertAlmostEqual(float(r["Delta_MCC_pp"]),float(r["MCC_after_pct"])-float(r["MCC_before_pct"]))
        # No intersecting MIL: before and after must be identical.
        other=self.put("other_regions.tsv","sample_id\tchrom\tstart\tend\nD1\t2\t100\t200\n")
        out=self.d/"no_overlap"
        self.run_script("reproduce/regional_exclusion.py","--manifest",mf,"--regions",other,"--out",out)
        v=next(rows(out/"regional_exclusion.tsv"))
        self.assertEqual(int(v["MIL_excluded"]),0)
        self.assertEqual(float(v["Delta_MCC_pp"]),0)
    def test_validation_extractor(self):
        o=self.d/"ecs"
        self.run_script("scripts/build_gnomad_blacklist.py","--vcf",ROOT/"examples/gnomad_example.vcf","--out",self.d/"af.tsv")
        self.run_script("reproduce/extract_validation_inputs.py","--manifest",ROOT/"examples/application.tsv",
                        "--profile","external-low","--preoverlapped","--blacklist",self.d/"af.tsv","--save-loci","--out",o)
        r=next(rows(o/"B_values.tsv"))
        self.assertEqual(int(r["retained_MILs"]),1)
        self.assertAlmostEqual(float(r["B_value"]),.6)
    def test_mil_summary(self):
        for n,after in (("af005",1),("af010",2),("af020",5)):
            self.put(n+".tsv",f"pair\tMCC_pct\tcase2_before\tretained_MILs\nD1\t0\t10\t{after}\nD1\t100\t0\t0\n")
        out=self.d/"mil"
        self.run_script("reproduce/mil_retention.py","--af005",self.d/"af005.tsv","--af010",self.d/"af010.tsv","--af020",self.d/"af020.tsv",
                        "--families",1,"--allow-custom-gradients","--out",out)
        t=list(rows(out/"Supplemental_Table_2_MILs.tsv"))
        self.assertEqual(len(t),2)
        self.assertEqual(float(t[0]["AF010_retained_fraction"]),.2)
        self.assertEqual(t[1]["AF010_retained_fraction"],"")
    def test_core_preserves_repeated_matches(self):
        # Both VCFs repeat the first qualifying locus once. The inner join
        # must retain four matching records there, plus the second locus.
        for name in ("offspring.vcf", "mother.vcf"):
            vcf = (ROOT / "examples" / name).read_text()
            first = next(line for line in vcf.splitlines()
                         if line.startswith("chr1\t1000\t"))
            self.put(name, vcf + first + "\n")
        manifest = self.put("samples.tsv",
                            "sample_id\tpair\tchild_vcf\tmother_vcf\n"
                            "D1\tD1\toffspring.vcf\tmother.vcf\n")
        banned = self.put("empty.tsv", "")
        out = self.d / "mils"
        proc = self.run_script("scripts/extract_MILs.py",
                               "--manifest", manifest, "--preoverlapped",
                               "--blacklist", banned, "--out", out)
        row = next(rows(out / "MIL_index.tsv"))
        self.assertEqual(int(row["duplicate_child"]), 1)
        self.assertEqual(int(row["duplicate_mother"]), 1)
        self.assertEqual(int(row["retained_MILs"]), 5)
        self.assertIn("all qualifying matches were retained", proc.stderr)
        b = self.d / "B.tsv"
        self.run_script("scripts/calculate_B_value.py",
                        "--index", out / "MIL_index.tsv", "--out", b)
        br = next(rows(b))
        self.assertEqual(float(br["ref_sum"]), 210.0)
        self.assertEqual(float(br["alt_sum"]), 290.0)
        self.assertAlmostEqual(float(br["B_value"]), 0.58)
    def test_cps_preAF_replay(self):
        self.put("case2.tsv","CHROM\tPOS\tREF\tALT\tREF_COUNT\tALT_COUNT\nchr1\t10\ta\tc\t30\t70\nchr1\t20\tG\tA\t50\t50\n")
        manifest=self.put("manifest.tsv","sample_id\tpair\tMCC_pct\tcase2_tsv\texpected_case2_before\nS1\tD1\t0\tcase2.tsv\t2\n")
        blacklist=self.put("af.tsv","1\t10\tA\tC\n")
        self.run_script("reproduce/extract_validation_inputs.py","--manifest",manifest,"--profile","cps-preAF","--blacklist",blacklist,"--out",self.d/"cps_replay")
        r=next(rows(self.d/"cps_replay/B_values.tsv"))
        self.assertEqual(int(r["retained_MILs"]),1)
        self.assertEqual(float(r["B_value"]),.5)
if __name__=="__main__":
    unittest.main()
