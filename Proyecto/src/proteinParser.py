from pdb_io import export_pdb as export_pdb_shared


def export_pdb(protein, filename, output_directory=None):
    return export_pdb_shared(
        protein,
        filename,
        output_directory=output_directory,
    )