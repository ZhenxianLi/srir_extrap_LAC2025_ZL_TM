import sys; sys.path.insert(0,'.')
import numpy as np, srirx as S
ir,fs,src,lst=S.load_sofa('/home/claude/data/sofa/50pct.sofa')
io=S.flat_idx(2,4); it=S.flat_idx(3,2)
prep=S.prepare_orig(ir[io],fs,src[io],lst[io]); tar=ir[it]
for name,f in [('lac',lambda: S.extrapolate(ir[io],prep,fs,(src[io],lst[io]),(src[it],lst[it]),method='lac')),
  ('tom_pwd',lambda: S.extrapolate_tomstyle(ir[io],prep,fs,(src[io],lst[io]),(src[it],lst[it]))),
  ('tom_nobeam',lambda: S.extrapolate_tomstyle(ir[io],prep,fs,(src[io],lst[io]),(src[it],lst[it]),beam=None)),
  ('tom_maxre',lambda: S.extrapolate_tomstyle(ir[io],prep,fs,(src[io],lst[io]),(src[it],lst[it]),beam='maxre')),
  ('tom_pwd_politis',lambda: S.extrapolate_tomstyle(ir[io],prep,fs,(src[io],lst[io]),(src[it],lst[it]),rot='politis'))]:
    y=f(); print(f"{name:18s} rms {S.rms_db_diff(y,tar):.2f} col {S.colouration(y,tar,fs):.2f} pwd {S.localisation(y,tar,fs):.3f} ds {S.great_circle(S.ds_doa(y,fs),S.ds_doa(tar,fs)):.1f}")
