import numpy as np
from mr_analysis_mcp.engine.mr_methods import MRInput,ivw_fixed_effect,mr_egger


def test_extreme_normal_tail_retains_small_nonzero_probability():
    # Independent R: 2*pnorm(10, lower.tail=FALSE) = 1.5239706048321051e-23.
    d=MRInput(np.array([1.,1.]),np.array([.001,.001]),
              np.array([1.,1.]),np.array([np.sqrt(2)/10]*2),['a','b'])
    result=ivw_fixed_effect(d)
    assert abs(result.pval/1.5239706048321051e-23-1)<1e-12


def test_egger_underdispersion_keeps_fixed_normal_interval_floor():
    bx=np.array([.1,.2,.3,.4]);by=.3*bx+np.array([.001,-.001,-.001,.001])
    r=mr_egger(MRInput(bx,np.full(4,.01),by,np.full(4,.05),list('abcd')))
    assert abs(r.se-.223606797749979)<1e-12
    assert abs((r.ci_upper-r.beta)/r.se-1.959963984540054)<1e-12
    assert (r.ci_lower<=0<=r.ci_upper)==(r.pval>=.05)


def test_egger_overdispersion_uses_t_interval_and_consistent_p():
    bx=np.array([.1,.2,.3,.4]);by=.3*bx+np.array([.1,-.1,-.1,.1])
    r=mr_egger(MRInput(bx,np.full(4,.01),by,np.full(4,.05),list('abcd')))
    # Independent R qt(.975,df=2).
    assert abs((r.ci_upper-r.beta)/r.se-4.302652729696142)<1e-10
    assert (r.ci_lower<=0<=r.ci_upper)==(r.pval>=.05)
