from prosapia.core import ManifestCtx


def build_linker_plddt_manifest(ctx: ManifestCtx):
    rows = []
    for name, row in ctx.ready.iterrows():
        n = int(ctx.lookup(name, "subunit_len"))
        L = int(ctx.lookup(name, "rfdiffusion4_linker_len"))
        rows.append((name, str(row[ctx.args.input_column]), str(n), str(L)))
    return rows
