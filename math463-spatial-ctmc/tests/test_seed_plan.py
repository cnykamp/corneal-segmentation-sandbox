import numpy as np
import pytest
from corneal_ctmc.seed_plan import allocate_seed_pairs, build_seed_plan
from corneal_ctmc.model import hexagonal_torus, simulate_many

def test_allocation_globally_unique_and_repeatable():
    betas=[-1,-.5,0,.5,1,1.5]
    plan,digest=build_seed_plan(2026121401,betas,5000,10000)
    flat=np.concatenate(list(plan.values())).ravel()
    assert len(flat)==340000
    assert len(np.unique(flat))==len(flat)
    assert flat.min()>=1 and flat.max()<2**31-1
    again,h=build_seed_plan(2026121401,betas,5000,10000)
    assert h==digest
    assert all(np.array_equal(again[k],plan[k]) for k in plan)
    assert (0,2,'cal') not in plan and (1,2,'cal') not in plan

def test_explicit_seeds_reproduce_and_reject_duplicates():
    nbr,_,degrees=hexagonal_torus(3,3)
    pairs=allocate_seed_pairs(19,5)
    args=(nbr,degrees,0.5,1.0,.211,[2],[0.,1.],1.,5)
    a=simulate_many(*args,seed_pairs=pairs)
    b=simulate_many(*args,seed=99,seed_pairs=pairs)
    for x,y in zip(a,b): np.testing.assert_equal(x,y)
    bad=pairs.copy(); bad[1,1]=bad[0,0]
    with pytest.raises(ValueError): simulate_many(*args,seed_pairs=bad)
    with pytest.raises(ValueError): simulate_many(*args,seed_pairs=pairs[:4])
    with pytest.raises(ValueError): simulate_many(*args,seed_pairs=np.zeros((5,2),dtype=int))

def test_different_master_changes_allocation():
    assert not np.array_equal(allocate_seed_pairs(1,100),allocate_seed_pairs(2,100))
    with pytest.raises(ValueError): allocate_seed_pairs(1,0)

def test_reject_mixed_or_duplicate_slots():
    from corneal_ctmc.seed_plan import validate_two_slot_metadata
    betas=[-1,0,1]
    _,digest=build_seed_plan(3,betas,2,3)
    base=dict(seed_allocation="shared_without_replacement_PCG64",
              seed_plan_master=3,seed_plan_sha256=digest,numpy_version=np.__version__,
              betas=betas,calibration_replicates_per_interacting_beta=2,
              validation_replicates_per_beta=3,n_cells=9,threshold_counts=[2],
              threshold_densities_cells_per_mm2=[500],calendar_observation_times_months=[0,1],
              operational_time_grid={"minimum":0,"maximum":12,"points":1201},
              early_postoperative_loss_fraction=.211,reference_hazard_per_month=.0064,
              initial_mean_cells=9*.789)
    a=dict(base,seed_plan_slot=0,seed=1)
    b=dict(base,seed_plan_slot=1,seed=2)
    validate_two_slot_metadata([a,b])
    for invalid in (dict(b,seed_plan_slot=0),dict(b,seed_plan_sha256="bad"),
                    dict(b,betas=[0,1]),dict(b,seed_allocation="legacy_with_replacement"),
                    dict(b,seed=1)):
        with pytest.raises(ValueError):validate_two_slot_metadata([a,invalid])
    with pytest.raises(ValueError):
        validate_two_slot_metadata([dict(a,seed_plan_sha256="bad"),dict(b,seed_plan_sha256="bad")])

def test_eight_slot_plan_is_globally_unique_and_validated():
    from corneal_ctmc.seed_plan import validate_planned_run_metadata
    betas=[-1,-.5,0,.5,1,1.5]
    plan,digest=build_seed_plan(2026121501,betas,7,11,slots=8)
    flat=np.concatenate(list(plan.values())).ravel()
    assert len(flat)==8*(5*7+6*11)*2
    assert len(np.unique(flat))==len(flat)
    meta=[]
    for slot in range(8):
        meta.append(dict(seed_allocation="shared_without_replacement_PCG64",
            seed_plan_slot=slot,seed_plan_slots=8,seed_plan_master=2026121501,
            seed_plan_sha256=digest,numpy_version=np.__version__,betas=betas,
            calibration_replicates_per_interacting_beta=7,
            validation_replicates_per_beta=11,n_cells=600,threshold_counts=[157,112,90],
            threshold_densities_cells_per_mm2=[700,500,400],
            calendar_observation_times_months=[0,6,12],operational_time_grid={"minimum":0,"maximum":12,"points":1201},
            early_postoperative_loss_fraction=.211,reference_hazard_per_month=.0064,
            initial_mean_cells=600*.789,seed=slot+10))
    assert validate_planned_run_metadata(meta)==digest
    with pytest.raises(ValueError):validate_planned_run_metadata(meta[:-1])
    with pytest.raises(ValueError):validate_planned_run_metadata(meta+[meta[0]])
    bad=[dict(x) for x in meta];bad[3]["seed_plan_sha256"]="bad"
    with pytest.raises(ValueError):validate_planned_run_metadata(bad)
