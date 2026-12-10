"""kod-link - detection of haplotype switch errors in haplotype-resolved
genome assemblies from the linkage of haplotype-specific k-mers in independent
long reads.

The workflow is: haplotype-specific marker discovery -> read scanning ->
per-split bridge and one-sided read counts with a per-read null model ->
partner contigs and junction bounds from the reads that cross a junction ->
switch-error events.
"""

__version__ = "1.0.0"

__all__ = ["__version__"]
