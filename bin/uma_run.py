#!/usr/bin/env python3
"""UMA energies for many arrangements of one set of atoms. Runs in opt/venv-uma, offline.

uma_run.py JOB.npz OUT.npz       JOB: weights, task, device, symbols, cell, positions (n, atoms, 3), and either
                                 forces (bool) or relax (true where an atom may move) with fmax and steps.
                                 guest (true for the guest's atoms) adds the energy of the same atoms with every
                                 link between host and guest removed from the model's graph: for each relaxed
                                 arrangement, otherwise for those listed in apart_at (by default the first).

That last energy is the zero of the interaction. UMA picks its expert weights from the composition of the whole
system and spreads a charge correction over all atoms, so the energies of host, guest and the two together, taken
from separate runs, do not add up even when the guest touches nothing.

fairchem supports CPUs and NVIDIA GPUs. On Apple's GPU the only step that fails is the final sum in double
precision, so that sum is done on the CPU here. src/hmfscreen/ml.py compares the two devices before using it.
"""
import copy, os, sys
os.environ.update(HF_HUB_OFFLINE="1", WANDB_MODE="disabled", PYTORCH_ENABLE_MPS_FALLBACK="0")
import numpy as np
import torch
from ase import Atoms
from ase.calculators.calculator import Calculator, all_changes
import fairchem.core.models.uma.escn_md as escn
import fairchem.core.models.uma.outputs as outputs
from fairchem.core.datasets.atomic_data import AtomicData, atomicdata_list_to_batch
from fairchem.core.units.mlip_unit.api.inference import InferenceSettings
from fairchem.core.units.mlip_unit.predict import MLIPPredictUnit


def reduce_on_cpu(v, batch, n):
    v = v.to("cpu").to(torch.float64); s = torch.zeros((n,) + v.shape[1:], dtype=torch.float64).index_add(0, batch.to("cpu"), v); return s, s


LINKS, CUT = escn.generate_graph, [None]          # CUT[0]: true for the guest's atoms while host and guest are to be held apart


def graph(*a, **k):
    g = LINKS(*a, **k)
    if CUT[0] is not None:
        i, j = g["edge_index"]; m = torch.as_tensor(CUT[0], device=i.device); keep = m[i] == m[j]; n = len(i)
        g.update({q: v[:, keep] if q == "edge_index" else v[keep] for q, v in g.items() if torch.is_tensor(v) and (q == "edge_index" or v.shape[:1] == (n,))})
    return g


escn.generate_graph = graph


class Model:
    """One composition, one task. The expert weights are merged for that composition on the first call."""
    def __init__(self, weights, task, device, atoms, forces):
        settings = InferenceSettings(tf32=False, activation_checkpointing=False, merge_mole=True, compile=False, torch_num_threads=4, execution_mode="umas_fast_pytorch", auto_add_default_untrained_tasks=False)
        self.unit = MLIPPredictUnit(weights, device="cpu", inference_settings=settings); self.task, self.device, self.want = task, device, forces; m = self.unit.model.module
        keep = {f"{task}_energy", f"{task}_forces"} if forces else {f"{task}_energy"}
        for v in m.dataset_to_tasks.values(): v[:] = [t for t in v if t.name in keep]
        for k in [k for k in m.tasks if k not in keep]: del m.tasks[k]
        for h in (m.backbone, *m.output_heads.values()):
            if (c := getattr(h, "regress_config", None) or getattr(getattr(h, "head", None), "regress_config", None)) is not None: c.forces, c.stress = forces, False
        self.unit.predict(self.data(atoms)); t = m.tasks[f"{task}_energy"]; self.norm, self.refs = copy.deepcopy(t.normalizer).cpu(), copy.deepcopy(t.element_references).cpu()
        if device != "cpu": outputs.reduce_node_to_system = reduce_on_cpu; self.unit.model.to(device)
        self.unit.model.requires_grad_(False)

    def data(self, atoms):
        atoms.info.update(charge=0, spin=0); return atomicdata_list_to_batch([AtomicData.from_ase(atoms, task_name=self.task, r_data_keys=["spin", "charge"], molecule_cell_size=None)])

    def __call__(self, atoms):
        """Total energy in eV and, if asked for, forces in eV/A."""
        d = self.data(atoms); x = d.clone().to(self.device)
        for k, v in x:
            if torch.is_tensor(v) and v.is_floating_point(): x[k] = v.to(torch.float32)
        if self.want: x["pos"].requires_grad_(True)
        with torch.enable_grad() if self.want else torch.no_grad(): o = self.unit.model(x)
        d["batch_full"], d["atomic_numbers_full"] = d.batch, d.atomic_numbers; e = self.refs.undo_refs(d, self.norm.denorm(o[f"{self.task}_energy"]["energy"].detach().cpu()))
        return float(e[0]), (self.norm.denorm(o[f"{self.task}_forces"]["forces"].detach().cpu()).numpy() if self.want else None)


class Calc(Calculator):
    implemented_properties = ["energy", "forces"]

    def __init__(self, model): super().__init__(); self.model = model

    def calculate(self, atoms=None, properties=None, system_changes=all_changes):
        super().calculate(atoms, properties, system_changes); e, f = self.model(atoms.copy()); self.results = dict(energy=e, forces=f)


def main(job, out):
    j = np.load(job, allow_pickle=False); P = j["positions"]; make = lambda p: Atoms(j["symbols"].tolist(), p, cell=j["cell"], pbc=True); relax = "relax" in j; at = j["apart_at"] if "apart_at" in j else [0]
    m = Model(str(j["weights"]), str(j["task"]), str(j["device"]), make(P[0]), relax or bool(j["forces"])); R = dict(energy_eV=[])
    if relax:
        from ase.constraints import FixAtoms
        from ase.optimize import LBFGS
        R |= dict(positions=[], fmax_eV_A=[], steps=[]); at = range(len(P))
        for p in P:
            a = make(p); a.set_constraint(FixAtoms(mask=~j["relax"])); a.calc = Calc(m); o = LBFGS(a, logfile=None, maxstep=0.1); o.run(fmax=float(j["fmax"]), steps=int(j["steps"]))
            for k, v in dict(energy_eV=a.get_potential_energy(), positions=a.positions.copy(), fmax_eV_A=float(np.linalg.norm(a.get_forces(), axis=1).max()), steps=o.nsteps).items(): R[k].append(v)
            print("relaxed", len(R["steps"]), "of", len(P), "in", o.nsteps, "steps", flush=True)
        P = R["positions"]
    else:
        F = []
        for n, p in enumerate(P, 1):
            e, f = m(make(p)); R["energy_eV"].append(e); F.append(f)
            if n % 200 == 0: print(n, "of", len(P), flush=True)
        if m.want: R["forces_eV_A"] = F
    if "guest" in j: CUT[0] = j["guest"]; R["apart_eV"] = [m(make(P[i]))[0] for i in at]
    np.savez(out, **{k: np.array(v) for k, v in R.items()})


if __name__ == "__main__": main(*sys.argv[1:3])
