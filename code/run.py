"""Offline-first command runner. Network is explicit: retrieve.py / setup_model.py."""
import argparse,subprocess,sys,os
from common import ROOT

def main():
    if len(sys.argv)>1 and sys.argv[1]=='followup':
        subprocess.run([sys.executable,'-B',str(ROOT/'followup.py'),*sys.argv[2:]],cwd=ROOT,check=True);return
    p=argparse.ArgumentParser();p.add_argument('stage',choices=['all','curate','plan','sensitivity-plan','features','explore','benchmark','sensitivity','diagnostics','report','verify']);p.add_argument('--fingerprint-only',action='store_true');a=p.parse_args()
    steps={'curate':['curate.py'],'plan':['benchmark.py','--plan'],'sensitivity-plan':['sensitivity.py','--plan'],'features':['features.py']+(['--fingerprint-only'] if a.fingerprint_only else []),
           'explore':['explore.py'],'benchmark':['benchmark.py'],'sensitivity':['sensitivity.py'],'diagnostics':['diagnostics.py'],'report':['report.py'],'verify':['verify.py']}
    for name in (steps if a.stage=='all' else [a.stage]):
        print('\nRunning',name,flush=True)
        subprocess.run([sys.executable,'-B',str(ROOT/steps[name][0]),*steps[name][1:]],cwd=ROOT,check=True)
if __name__=='__main__':main()
