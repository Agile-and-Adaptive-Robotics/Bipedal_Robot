"""Collapse a nonspiking network between named neurons at a held equilibrium."""
import argparse
import json
from pathlib import Path

from . import load_network, save
from .families import FAMILIES, snapshot
from .report import write_json


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("network", help="W2L, W2Lvar, s3k, syn6, BiW2Lvar+, or a .asim, .npz, or .json path")
    cli.add_argument("--list", action="store_true", help="print neuron names and IDs")
    cli.add_argument("--four-cell", action="store_true",
                     help="BiW2Lvar+ only, use the trained RF/hamstring four-cell circuit")
    cli.add_argument("--input")
    cli.add_argument("--output")
    cli.add_argument("--drive", choices=["current", "voltage"], default="voltage")
    cli.add_argument("--point", type=Path, help="JSON object of neuron name or ID to operating mV")
    cli.add_argument("--profile", choices=["source", "fsa20"], default="source")
    cli.add_argument("--polynomial", action=argparse.BooleanOptionalAction, default=None,
                     help="also expand the polynomial ratio (automatic up to 100 relevant states)")
    cli.add_argument("--out", type=Path)
    args = cli.parse_args()
    if args.four_cell and args.network.lower() != "biw2lvar+":
        cli.error("--four-cell applies only to BiW2Lvar+")
    try:
        info = None
        if args.network.lower() in FAMILIES:
            net, info = snapshot(args.network, four_cell=args.four_cell)
        else:
            net = load_network(args.network)
        if args.profile == "fsa20":
            net = net.fsa20()
        if args.list:
            for name, uid, rest, op in zip(net.names, net.ids, net.rest, net.operating):
                print(f"{name}\t{uid}\trest {rest:g} mV\tpoint {op:g} mV")
            return
        if not all((args.input, args.output, args.out)):
            cli.error("Supply --input, --output, and --out, or use --list")
        point = json.loads(args.point.read_text(encoding="utf-8-sig")) if args.point else {}
        t = net.linearize(point).transfer(args.input, args.output, args.drive)
        result = save(t, args.out, args.network, args.profile, polynomial=args.polynomial)
        if info is not None:
            info.update(profile=args.profile, point_overrides=point)
            write_json(args.out/"builder.json", info)
        print(json.dumps(result, indent=2, allow_nan=False))
        if not result["stable"]:
            print("Unstable operating point. The algebraic gain and phase do not predict "
                  "a settled physical response. See states.csv and --point.")
        print(args.out.resolve()/"symbolic.txt")
    except (KeyError, ValueError, OSError, ArithmeticError) as exc:
        cli.error(str(exc))


if __name__ == "__main__":
    main()

