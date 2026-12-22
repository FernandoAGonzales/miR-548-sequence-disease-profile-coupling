from pathlib import Path
import argparse, gzip, shutil, subprocess, sys, hashlib
p=argparse.ArgumentParser();p.add_argument('out',type=Path);a=p.parse_args()
root=Path(__file__).resolve().parents[1];o=a.out.resolve();o.mkdir(parents=True,exist_ok=True)
baseline=root/'Historical_v58/biomolecules-4632895-baseline-data-only.zip'
ontology=o/'mondo.obo'
with gzip.open(root/'Reproducibility/mondo.obo.gz','rb') as f, ontology.open('wb') as g:shutil.copyfileobj(f,g)
assert hashlib.sha256(ontology.read_bytes()).hexdigest()=='2631e8e165d41def1a46749adb1ce0a336c8aba7f6bc0978729592cee8fed60b'
matrix=o/'mondo_statistics';matrix.mkdir(exist_ok=True)
stat=root/'S10_Sequence_disease_statistics/Round2'
def run(script,*args):subprocess.run([sys.executable,str(script),*map(str,args)],check=True)
run(root/'S8_Disease_profiles/Round2/build_round2_matrices.py',baseline,ontology,root/'Round2_Integration/matrix_inputs',matrix)
run(stat/'test_robustness.py',baseline,ontology,matrix)
run(root/'Reproducibility/recompute_binary_portable.py',baseline,matrix,o/'binary_statistics')
