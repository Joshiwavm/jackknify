"""Command-line entry point. Importing the jackknify package starts CASA."""

import argparse
import os
from contextlib import closing
from pathlib import Path


def _data_desc_ids(parser, source, field, spws, data_col):
    # tclean selects by spectral window, ms.selectinit by DATA_DESC_ID.
    from casatools import msmetadata, table

    with closing(table()) as ms:
        ms.open(str(source), nomodify=True)
        columns = ms.colnames()
        for name in ("DATA", data_col):
            if name not in columns:
                parser.error(f"{source} has no {name} column")

    with closing(msmetadata()) as metadata:
        metadata.open(str(source))
        if field >= metadata.nfields():
            parser.error(f"no field {field} in {source}")
        available = metadata.spwsforfield(field)
        ids = []
        for spw in spws:
            if spw not in available:
                parser.error(f"no data for spectral window {spw} in field {field}")
            matches = metadata.datadescids(spw=spw)
            if len(matches) != 1:
                parser.error(f"spectral window {spw} must have one data description ID")
            ddid = int(matches[0])
            pol = metadata.polidfordatadesc(ddid)
            # The loader averages two parallel hands. CASA Stokes codes
            # 9 and 12 are XX and YY, 5 and 8 are RR and LL.
            if sorted(metadata.corrtypesforpol(pol)) not in ([9, 12], [5, 8]):
                parser.error(f"spectral window {spw} must have only XX/YY or RR/LL")
            ids.append(ddid)
        return ids


def main(argv=None):
    parser = argparse.ArgumentParser(
        prog="jackknify", description="Jackknife ALMA visibilities and image each sample."
    )
    parser.add_argument("--msname", required=True, type=Path, help="input Measurement Set")
    parser.add_argument("--outdir", type=Path, default=Path("jackknify-output"),
                        help="new output directory (default: jackknify-output)")
    parser.add_argument("--data-col", type=str.upper, choices=("DATA", "CORRECTED_DATA"),
                        default="DATA", help="input visibility column (default: DATA)")
    parser.add_argument("--field", required=True, type=int, help="field ID")
    parser.add_argument("--spws", required=True, type=int, nargs="+", help="spectral window IDs")
    parser.add_argument("--band", required=True, help="ALMA band, e.g. Band7")
    parser.add_argument("--array", required=True, help="array configuration, e.g. C7 or 7m")
    parser.add_argument("--iters", type=int, default=1, help="number of samples (default: 1)")
    parser.add_argument("--seed", type=int, default=42, help="first random seed (default: 42)")
    args = parser.parse_args(argv)

    if args.iters < 1 or args.seed < 0 or args.seed + args.iters > 2**32:
        parser.error("--iters must be positive and all seeds must be in [0, 2**32)")
    if args.field < 0 or min(args.spws) < 0 or len(set(args.spws)) != len(args.spws):
        parser.error("field and spectral window IDs must be non-negative and windows unique")

    source = args.msname.expanduser().resolve()
    output = args.outdir.expanduser().resolve()
    if not (source / "table.dat").is_file():
        parser.error(f"{source} is not a Measurement Set directory")
    if any(parent.exists() and parent.samefile(source) for parent in output.parents):
        parser.error("--outdir must be outside the input Measurement Set")
    try:
        output.mkdir(parents=True)
    except OSError as error:
        parser.error(f"--outdir must be a new directory: {error}")

    # CASA writes logs and .last files in the working directory.
    cwd = Path.cwd()
    try:
        os.chdir(output)
        from jackknify import Jack, RESOLUTIONS

        if RESOLUTIONS.get((args.array, args.band), ...) is ...:
            parser.error(f"unsupported array and band: {args.array} {args.band}")
        ddids = _data_desc_ids(parser, source, args.field, args.spws, args.data_col)
        job = Jack(
            fname=str(source), outdir="./", fields=[str(args.field)],
            spws=[list(map(str, args.spws))], band=args.band, array=args.array,
            data_col=args.data_col.lower(), data_desc_ids=[ddids],
        )
        job.run(samples=args.iters, seed=args.seed)
    finally:
        os.chdir(cwd)
