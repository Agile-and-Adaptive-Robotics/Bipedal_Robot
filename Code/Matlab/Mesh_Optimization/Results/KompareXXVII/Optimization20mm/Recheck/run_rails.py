from pathlib import Path
import subprocess,concurrent.futures
root=Path(__file__).resolve().parent
def check(job):
    action,k=job
    log=root/f'rail_{action}_{k}.log'
    with log.open('w') as f:
        subprocess.run(['matlab','-singleCompThread','-batch',f"rail20('{action}',{k})"],cwd=root,stdout=f,stderr=subprocess.STDOUT,check=True,timeout=300)
    print(log.read_text(errors='replace')[-300:],flush=True)
if __name__=='__main__':
    for action in ['dense','verify']:
        with concurrent.futures.ThreadPoolExecutor(6) as pool:
            list(pool.map(check,[(action,j) for j in range(1,7)]))
        check((action,-1))

