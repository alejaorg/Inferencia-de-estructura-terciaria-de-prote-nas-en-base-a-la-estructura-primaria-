import argparse

from ..api import FoldingAPI
from ..configuration import get_project_paths
from ..visualization import ProteinViewer
from ..pipeline import run_pipeline


def build(args):
    result = FoldingAPI().build(
        sequence=args.sequence,
        output=args.output,
        temperature=args.temperature,
        alpha=args.alpha,
        steps=args.steps,
        seed=args.seed,
    )
    print(f"Energía final: {result['energy']:.3f}")
    print(f"PDB generado: {result['path']}")


def view(args):
    viewer = ProteinViewer(args.pdb)
    viewer.info()
    viewer.show(
        style=args.style,
        color_by=args.color,
        background=args.background,
    )


def compare(args):
    result = FoldingAPI().compare(args.generated, args.reference)
    print(f"RMSD: {result['rmsd']:.3f} Å")
    print(f"Similitud: {result['similarity']:.2f}%")


def pipeline(args):
    run_pipeline()


def main(argv=None):
    parser = argparse.ArgumentParser(
        description="Herramientas de inferencia y análisis de proteínas",
    )
    subcommands = parser.add_subparsers(dest="command", required=True)

    build_parser = subcommands.add_parser("build", help="Generar y optimizar una proteína")
    build_parser.add_argument("sequence")
    build_parser.add_argument("-o", "--output", default="protein.pdb")
    build_parser.add_argument("--temperature", type=float, default=10.0)
    build_parser.add_argument("--alpha", type=float, default=0.995)
    build_parser.add_argument("--steps", type=int, default=1000)
    build_parser.add_argument("--seed", type=int, default=None)
    build_parser.set_defaults(func=build)

    view_parser = subcommands.add_parser("view", help="Visualizar un PDB")
    view_parser.add_argument("pdb")
    view_parser.add_argument("--style", default="full")
    view_parser.add_argument(
        "--color",
        choices=("chain", "element", "residue"),
        default="residue",
    )
    view_parser.add_argument(
        "--background",
        choices=("dark", "light"),
        default="dark",
    )
    view_parser.set_defaults(func=view)

    compare_parser = subcommands.add_parser("compare", help="Comparar dos PDB")
    compare_parser.add_argument("generated")
    compare_parser.add_argument("reference")
    compare_parser.set_defaults(func=compare)

    pipeline_parser = subcommands.add_parser("pipeline", help="Ejecutar el batch completo")
    pipeline_parser.set_defaults(func=pipeline)

    args = parser.parse_args(argv)
    args.func(args)


if __name__ == "__main__":
    main()
