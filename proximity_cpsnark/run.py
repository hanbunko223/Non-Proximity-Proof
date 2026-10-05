#!/usr/bin/env python3
"""Build and execute the isolated benchmark; default: complete setup and benchmark."""
import os, pathlib, subprocess, sys
root=pathlib.Path(__file__).resolve().parent
os.environ.setdefault('RAYON_NUM_THREADS','8')
subprocess.run(['cargo','build','--release','--locked'],cwd=root,check=True)
binary=root/'target/release/proximity_cpsnark'
commands=[sys.argv[1:]] if len(sys.argv)>1 else [['circuit-test'],['setup'],['test'],['bench'],['verify']]
for args in commands:
    subprocess.run([str(binary),*args],cwd=root,check=True)
