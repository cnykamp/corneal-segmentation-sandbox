"""Collision-free allocation of positive 31-bit seeds for a frozen experiment."""
from __future__ import annotations
import hashlib
import numpy as np

MODULUS = 2**31

def allocate_seed_pairs(master_seed: int, n_pairs: int) -> np.ndarray:
    """Sample without replacement from the legacy seed domain.

    A single shared plan is sliced by batch/role, not independently generated
    per batch. Unique seeds eliminate exact seed reuse, not all potential PRNG
    correlations or mathematical overlap of generated streams.
    """
    if not 0 < n_pairs <= (MODULUS - 2)//2:
        raise ValueError("Invalid seed-plan size")
    # Generator.choice on a scalar population samples without replacement.
    rng = np.random.Generator(np.random.PCG64(master_seed))
    flat = rng.choice(MODULUS-2, size=2*n_pairs, replace=False) + 1
    return np.asarray(flat, dtype=np.int64).reshape(n_pairs,2)

def build_seed_plan(master_seed, betas, n_cal, n_val, slots=2):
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

def validate_two_slot_metadata(metadata):
    """Reject mixing planned runs or aggregating the same slot twice."""
    if len(metadata) != 2:
        raise ValueError("Expected exactly two run metadata objects")
    modes = [m.get("seed_allocation", "legacy_with_replacement") for m in metadata]
    if modes == ["legacy_with_replacement", "legacy_with_replacement"]:
        if metadata[0]["seed"] == metadata[1]["seed"]:
            raise ValueError("Duplicate legacy run seed")
        return
    if modes != ["shared_without_replacement_PCG64"] * 2:
        raise ValueError("Cannot combine legacy and planned runs")
    if {m["seed_plan_slot"] for m in metadata} != {0, 1}:
        raise ValueError("Expected distinct plan slots 0 and 1")
    for key in ("seed_plan_master", "seed_plan_sha256", "numpy_version", "betas",
                "calibration_replicates_per_interacting_beta",
                "validation_replicates_per_beta", "n_cells", "threshold_counts",
                "threshold_densities_cells_per_mm2", "calendar_observation_times_months",
                "operational_time_grid", "early_postoperative_loss_fraction",
                "reference_hazard_per_month", "initial_mean_cells"):
        if metadata[0][key] != metadata[1][key]:
            raise ValueError("Inconsistent run metadata: " + key)
    if metadata[0]["seed"] == metadata[1]["seed"]:
        raise ValueError("Run labels must be distinct")
    m = metadata[0]
    _, digest = build_seed_plan(m["seed_plan_master"], m["betas"],
                                m["calibration_replicates_per_interacting_beta"],
                                m["validation_replicates_per_beta"])
    if digest != m["seed_plan_sha256"]:
        raise ValueError("Seed-plan digest does not reconstruct in this environment")
