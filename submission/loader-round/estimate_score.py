"""Combined score estimate from the three verifier reports.

Score = (prod_b reference_b / cost_b) ** (1/3), with the costs of the
competition's sample submission as references.
"""

import argparse
import json
from pathlib import Path

REFERENCE = {
    "invsqrt": 2076774.233715282,
    "dqi": 24439463583672.93,
    "dfthcsos": 3355599588.3155375,
}


def score(costs: dict[str, float]) -> float:
    product = 1.0
    for task, reference in REFERENCE.items():
        product *= reference / costs[task]
    return product ** (1 / 3)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    for task in REFERENCE:
        parser.add_argument(f"--{task}", type=Path, required=True, nargs="+",
                            help=f"{task} verifier JSON report(s)")
    args = parser.parse_args()
    costs = {task: [json.loads(p.read_text())["score"] for p in getattr(args, task)]
             for task in REFERENCE}
    low = score({task: max(values) for task, values in costs.items()})
    high = score({task: min(values) for task, values in costs.items()})
    print(json.dumps({"costs": costs, "estimate_low": low, "estimate_high": high}, indent=2))


if __name__ == "__main__":
    main()
