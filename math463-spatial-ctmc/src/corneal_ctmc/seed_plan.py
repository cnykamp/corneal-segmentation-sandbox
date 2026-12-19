"""Collision-free allocation of positive 31-bit seeds for frozen experiments."""
from __future__ import annotations
import hashlib
import numpy as np

MODULUS = 2**31

def allocate_seed_pairs(master_seed: int, n_pairs: int) -> np.ndarray:
    """Sample positive 31-bit seeds without replacement across both RNG roles."""
    if not 0 < n_pairs <= (MODULUS - 2)//2:
        raise ValueError("Invalid seed-plan size")
    rng = np.random.Generator(np.random.PCG64(master_seed))
    flat = rng.choice(MODULUS-2, size=2*n_pairs, replace=False) + 1
    return np.asarray(flat, dtype=np.int64).reshape(n_pairs,2)

def build_seed_plan(master_seed, betas, n_cal, n_val, slots=2):
    """Create one globally unique plan, sliced by slot, beta, and RNG role."""
    if n_cal < 2 or n_val < 2 or slots < 1:
        raise ValueError("Invalid batch design")
    batches = [(slot, k, role, count)
               for slot in range(slots) for k,b in enumerate(betas)
               for role,count in (("cal",n_cal),("val",n_val))
               if role != "cal" or b != 0]
    pairs = allocate_seed_pairs(master_seed, sum(x[3] for x in batches))
    plan = {}
    start = 0
    for slot,k,role,count in batches:
        plan[slot,k,role] = pairs[start:start+count]
        start += count
    return plan, hashlib.sha256(pairs.astype("<i8").tobytes()).hexdigest()

def validate_planned_run_metadata(metadata):
    """Validate a complete multi-slot experiment and reconstruct its seed hash."""
    if len(metadata) < 2:
        raise ValueError("At least two run slots are required")
    modes=[m.get("seed_allocation","legacy_with_replacement") for m in metadata]
    if modes != ["shared_without_replacement_PCG64"]*len(metadata):
        raise ValueError("All runs must use the shared no-replacement seed plan")
    slots=[int(m["seed_plan_slot"]) for m in metadata]
    if len(set(slots))!=len(slots):
        raise ValueError("Duplicate seed-plan slots")
    expected_slots=int(metadata[0].get("seed_plan_slots",len(metadata)))
    if set(slots)!=set(range(expected_slots)) or len(metadata)!=expected_slots:
        raise ValueError("Expected every seed-plan slot exactly once")
    keys=("seed_plan_master","seed_plan_sha256","seed_plan_slots","numpy_version",
          "betas","calibration_replicates_per_interacting_beta",
          "validation_replicates_per_beta","n_cells","threshold_counts",
          "threshold_densities_cells_per_mm2","calendar_observation_times_months",
          "operational_time_grid","early_postoperative_loss_fraction",
          "reference_hazard_per_month","initial_mean_cells")
    for key in keys:
        values=[m.get(key) for m in metadata]
        if any(v!=values[0] for v in values[1:]):
            raise ValueError("Inconsistent run metadata: "+key)
    if len({int(m["seed"]) for m in metadata})!=len(metadata):
        raise ValueError("Run labels must be distinct")
    m=metadata[0]
    _,digest=build_seed_plan(m["seed_plan_master"],m["betas"],
        m["calibration_replicates_per_interacting_beta"],
        m["validation_replicates_per_beta"],slots=expected_slots)
    if digest!=m["seed_plan_sha256"]:
        raise ValueError("Seed-plan digest does not reconstruct in this environment")
    return digest

def validate_two_slot_metadata(metadata):
    """Backward-compatible validator for the frozen two-slot 2026-12-12 runs."""
    if len(metadata)==2 and all(m.get("seed_allocation")=="shared_without_replacement_PCG64" for m in metadata):
        # Historical metadata predates seed_plan_slots; reconstruct the original plan.
        a,b=metadata
        if int(a["seed"])==int(b["seed"]): raise ValueError("Run labels must be distinct")
        if {int(a["seed_plan_slot"]),int(b["seed_plan_slot"])}!={0,1}:
            raise ValueError("Expected distinct plan slots 0 and 1")
        for key in ("seed_plan_master","seed_plan_sha256","numpy_version","betas",
                    "calibration_replicates_per_interacting_beta","validation_replicates_per_beta",
                    "n_cells","threshold_counts","threshold_densities_cells_per_mm2",
                    "calendar_observation_times_months","operational_time_grid",
                    "early_postoperative_loss_fraction","reference_hazard_per_month","initial_mean_cells"):
            if a[key]!=b[key]: raise ValueError("Inconsistent run metadata: "+key)
        _,digest=build_seed_plan(a["seed_plan_master"],a["betas"],
            a["calibration_replicates_per_interacting_beta"],a["validation_replicates_per_beta"],slots=2)
        if digest!=a["seed_plan_sha256"]: raise ValueError("Historical seed-plan digest mismatch")
        return digest
    if len(metadata)==2 and all(m.get("seed_allocation")=="legacy_with_replacement" for m in metadata):
        if metadata[0]["seed"]==metadata[1]["seed"]: raise ValueError("Duplicate legacy run seed")
        return None
    return validate_planned_run_metadata(metadata)
