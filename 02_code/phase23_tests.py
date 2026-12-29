"""Fast deterministic tests; no discovery or detector invocation."""
from pathlib import Path
import numpy as np
import pandas as pd
from phase23_discovery import residual, real_queue, ROOT

def main():
    x = np.arange(10.)
    design = np.c_[np.ones(len(x)), x]
    sig = np.linspace(1,2,10)
    y = 7+3*x
    assert np.max(np.abs(residual(y,design,sig))) < 1e-10
    # Dimming and brightening of the same shape have equal null distance.
    delta = np.sin(x)
    assert np.allclose(residual(y+delta,design,sig),-residual(y-delta,design,sig))
    d = real_queue(ROOT/"archives/v0.21.0/phase21_discovery_scores.csv")
    q = d[d.phase23_priority.notna()].sort_values("phase23_priority")
    assert len(q)==20 and q.source_id.is_unique and not q.candidate.any()
    assert q.phase23_lane.value_counts().to_dict()=={"J_joint":10,"A_al":10}
    assert q.phase23_priority.tolist()==list(range(1,21))
    j=q[q.phase23_lane=="J_joint"]; a=q[q.phase23_lane=="A_al"]
    assert j.dchi2_joint_point.is_monotonic_decreasing and a.dchi2_AL_point.is_monotonic_decreasing
    assert set(q.phase23_disposition)=={"FOLLOWUP_ONLY_REJECTED"}
    assert set(d.v4_real_scoring)=={"NOT_RUN"} and set(d.independent_followup)=={"NOT_DONE"}
    print("PASS: nuisance profiling, signed signal symmetry, immutable real archive, two disjoint ranking lanes, no candidate promotion")
if __name__=="__main__":main()
