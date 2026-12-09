# 23b (exploratory, no new fits): why does the strict convergence rule fail? Reads the 400 saved Study 2 CSVs.
# Adapted from ../V5_study2/diag_23b.py for Study 2b (two schemes, 25 fits each); same rules, no new fits.
import pandas as pd, numpy as np, glob, sys
d=pd.concat([pd.read_csv(f) for f in sorted(glob.glob(sys.argv[1]+'/*.csv'))],ignore_index=True)
f=d.drop_duplicates(['scheme','rep']).copy()
f['fail_rhat']=f.max_rhat>1.01
f['fail_essb']=f.min_ess_bulk<400
f['fail_esst']=f.min_ess_tail<400
f['fail_div']=f.frac_div>0.005
f['strict']=~(f.fail_rhat|f.fail_essb|f.fail_esst|f.fail_div)
assert (f.strict==f.converged.astype(bool)).all(), "strict rule not reproduced"
# worst parameter by R-hat / ESS bulk from the diag rows
dg=d[d.level=='diag'][['scheme','rep','estimand']].copy()
dg['kind']=dg.estimand.str.extract(r'^(worst_(?:rhat|ess_bulk))_')[0]
dg['par']=dg.estimand.str.replace(r'^worst_(?:rhat|ess_bulk)_','',regex=True)
w=dg.pivot_table(index=['scheme','rep'],columns='kind',values='par',aggfunc='first').reset_index()
f=f.merge(w,on=['scheme','rep'],how='left')
order=['fixed','random']
print("== Fails per criterion (share of 25 fits; a fit can fail several) ==")
print(f.groupby('scheme')[['fail_rhat','fail_essb','fail_esst','fail_div']].mean().loc[order].round(2))
print("\n== Strict pass / location pass ==")
print(f.groupby('scheme')[['strict','converged_loc']].mean().loc[order].round(2))
print("\n== Only-one-criterion failures: which criterion is the sole reason (among strict failures) ==")
fl=f[~f.strict].copy(); fl['n_fail']=fl[['fail_rhat','fail_essb','fail_esst','fail_div']].sum(axis=1)
print(fl.groupby('scheme').n_fail.value_counts().unstack(fill_value=0).loc[order])
print("\n== Worst-R-hat parameter among strict failures with R-hat>1.01 ==")
print(pd.crosstab(fl[fl.fail_rhat].scheme, fl[fl.fail_rhat].worst_rhat).reindex(order))
print("\n== Worst-ESS parameter among strict failures with ESS bulk<400 ==")
print(pd.crosstab(fl[fl.fail_essb].scheme, fl[fl.fail_essb].worst_ess_bulk).reindex(order))
print("\n== Severity: quantiles of max R-hat and min ESS bulk (all fits) ==")
print(f.groupby('scheme').max_rhat.quantile([.5,.9,.99]).unstack().loc[order].round(3))
print(f.groupby('scheme').min_ess_bulk.quantile([.1,.5,.9]).unstack().loc[order].round(0))
print("\n== Divergences: mean count and share of fits with any ==")
print(f.groupby('scheme').agg(mean_div=('n_div','mean'),any_div=('n_div',lambda s:(s>0).mean())).loc[order].round(2))
# does strict failure matter for the registered measure? Spearman of alpha among loc-converged fits
ind=d[(d.level=='individual')&(d.estimand=='alpha_spearman')][['scheme','rep','estimate']].rename(columns={'estimate':'sp_alpha'})
f=f.merge(ind,on=['scheme','rep'],how='left')
c=f[f.converged_loc.astype(bool)]
print("\n== Spearman alpha among location-converged fits: strict-pass vs strict-fail ==")
t=c.groupby(['scheme','strict']).sp_alpha.agg(['count','mean']).round(3)
print(t.unstack().reindex(order))
# same restricted to fits whose ONLY failing parameter is rho (worst rhat and worst ess both rho)
f['rho_only']=(~f.strict)&((~f.fail_rhat)|(f.worst_rhat=='rho'))&((~f.fail_essb)|(f.worst_ess_bulk=='rho'))&(~f.fail_div)&(~f.fail_esst)
print("\n== Strict failures where, as far as the diag rows show, rho alone is the culprit (ess_tail not attributable) ==")
print(f.groupby('scheme').rho_only.agg(['sum']).loc[order].T)
f.to_csv('diag_23b_study2b_per_fit.csv',index=False)
