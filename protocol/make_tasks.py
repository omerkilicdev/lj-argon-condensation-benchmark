"""Write the task list of batch LJ01 (one line per run: tag, then LAMMPS -var arguments).

Usage: python3 protocol/make_tasks.py > md/tasks_lj01.txt
Run lengths and seed counts follow PREDICTIONS_LJ01_amendment.md (vacuum mass loss). Seeds are
deterministic (temperature index, energy index, seed index) so the list can be regenerated.
"""
TEMPS = {"T701": 0.701, "T751": 0.751, "T851": 0.851, "T1002": 1.002}
ENERGIES = [0.25, 0.5, 1.0, 2.0, 3.0]
# T tag: (steps per run, deposit spacing, seeds per energy)
PLAN = {"T701": (360000, 1200, 3), "T751": (180000, 1200, 6), "T851": (90000, 1200, 12), "T1002": (30000, 600, 18)}
CLOSED_STEPS, CLOSED_SEEDS, EVAP_SEEDS = 400000, 2, 3


def line(tag: str, t: float, seed: int, steps: int, mode: int, en: float, every: int | None = None) -> str:
    s = f"{tag} -var T {t} -var seed {seed} -var steps {steps} -var mode {mode} -var en {en}"
    return s + (f" -var every {every}" if every else "")


def main() -> None:
    out = [line("mirror_T851_e1", 0.851, 10101, 240000, 3, 1.0, every=12000)]
    for ti, (tn, t) in enumerate(TEMPS.items()):
        steps, every, nseed = PLAN[tn]
        for s in range(1, CLOSED_SEEDS + 1):
            out.append(line(f"closed_{tn}_s{s}", t, 20000 + 100 * ti + s, CLOSED_STEPS, 2, 1.0))
        for s in range(1, EVAP_SEEDS + 1):
            out.append(line(f"evap_{tn}_s{s}", t, 30000 + 100 * ti + s, steps, 0, 1.0))
        for ei, en in enumerate(ENERGIES):
            for s in range(1, nseed + 1):
                out.append(line(f"dep_{tn}_e{en:g}_s{s}", t, 40000 + 1000 * ti + 20 * ei + s, steps, 1, en, every))
    print("\n".join(out))


if __name__ == "__main__":
    main()
