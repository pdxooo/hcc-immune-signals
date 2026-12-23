from pathlib import Path
import sys
w=Path(__file__).resolve().parent
rev=w.parent.parent
sys.path.insert(0,str(rev/'Biology_Additional_20261212/code'))
from base import *
out=w.parent; en=out/'英文修订';cn=out/'中文审阅'
res=w/'analysis';res.mkdir(exist_ok=True)
def write2(x,n):
 d=pd.DataFrame(x);d.to_csv(res/(n+'.csv'),index=False,encoding='utf-8-sig');return d
def rd(n):return pd.read_csv(res/(n+'.csv'))
def expr(co):return pd.read_parquet(R/'inputs'/(co+'.parquet'),use_threads=False).loc[inp(co).index]

