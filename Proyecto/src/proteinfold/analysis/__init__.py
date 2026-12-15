import comparatorPDB as legacy_comparator
import comparison_result as legacy_result

align_coords = legacy_comparator.align_coords
calculate_rmsd = legacy_comparator.calculate_rmsd
rmsd_to_similarity = legacy_comparator.rmsd_to_similarity
compare_structures = legacy_comparator.compare_structures
compare_structures_typed = legacy_comparator.compare_structures_typed
ComparisonResult = legacy_result.ComparisonResult

__all__ = [
    "align_coords",
    "calculate_rmsd",
    "rmsd_to_similarity",
    "compare_structures",
    "compare_structures_typed",
    "ComparisonResult",
]
