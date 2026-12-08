import sys,time; sys.path.insert(0,'.')
import numpy as np, srirx as S
ir,fs,src,lst=S.load_sofa('/home/claude/data/sofa/50pct.sofa')
io=S.flat_idx(2,4); it=S.flat_idx(3,2)
prep=S.prepare_orig(ir[io],fs,src[io],lst[io])
tar=ir[it]
M=[('orig',None),('lac',dict(method='lac')),('bf_branch',dict(method='bf_branch',bf_variant='branch')),
 ('bf_fixsh',dict(method='bf_branch',bf_variant='fixsh')),('bf_sub_fixsh_b1',dict(method='bf_sub',bf_variant='fixsh',beta=1.0)),('bf_sub_maxre',dict(method='bf_sub',bf_variant='maxre',beta=1.0)),
 ('lac_rotfix',dict(method='lac',rot='between')),('bf_sub_pwd',dict(method='bf_sub',bf_variant='pwd',beta=1.0)),('bf_sub_maxre_rotfix',dict(method='bf_sub',bf_variant='maxre',beta=1.0,rot='between'))]
for name,kw in M:
    y=ir[io] if kw is None else S.extrapolate(ir[io],prep,fs,(src[io],lst[io]),(src[it],lst[it]),**kw)
    print(f"{name:22s} rms {S.rms_db_diff(y,tar):.2f} col {S.colouration(y,tar,fs):.2f} pwd {S.localisation(y,tar,fs):.3f} ds {S.great_circle(S.ds_doa(y,fs),S.ds_doa(tar,fs)):.1f}")
