import protein_geometry as legacy_geometry

for name in dir(legacy_geometry):
    if not name.startswith("_"):
        globals()[name] = getattr(legacy_geometry, name)
