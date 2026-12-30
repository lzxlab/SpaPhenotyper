# Synora source used by SpaPhenotyper

[GetBoundary.R](GetBoundary.R) and [GetDist2Boundary.R](GetDist2Boundary.R) contain the in-memory boundary and distance functions from Synora 1.3.0 by Jun-Teng Li. The R function bodies and formal arguments in both files were checked against the installed Synora package used for the release tests. These files are distributed under [GPL version 3](COPYING).

SpaPhenotyper sources the two files directly and uses the single-data-frame interface. For chunk processing, additional spatial metrics, plotting, package datasets and package-level examples, use the [full Synora repository](https://github.com/GabrielJuntengLi/Synora). Its development version may differ from this snapshot.

The [synthetic example](../examples/demo.R) exercises both functions. [Analysis settings](../docs/methods.md) describe the tumor indicator, boundary parameters and signed distances.
