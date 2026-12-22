<div align="center">

<h1><img src="assets/knomes-banner.svg" alt="Knomes" width="400"></h1>

<em><b>K</b>-mers based tool for comparing ge<b>nomes</b> in Java</em>[^banner]

</div>

[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT)

## Class diagram

Workflow of the genome analysis pipeline, built with [mermaid](https://mermaid.js.org/):

```mermaid
---
config:
  class:
    hideEmptyMembersBox: true
---
classDiagram
    direction TB

    class Main
    class Input
    class Output
    class PhylogenyLauncher
    class DistanceMatrix
    class AgglomerativeTreeBuilder
    class UPGMA
    class NJ
    class BioNJ
    class SLC
    class MidpointRooting
    class TreeDrawer
    class MashDistance
    class SketchBuilder
    class KmerHasher
    class Kmers

    Main ..> Output : writes computations to folder with
    Main ..> Input : reads FASTA with
    Main ..> PhylogenyLauncher : starts

    PhylogenyLauncher ..> DistanceMatrix : computes matrix with
    PhylogenyLauncher ..> AgglomerativeTreeBuilder : builds trees with
    PhylogenyLauncher ..> TreeDrawer : draws trees with

    AgglomerativeTreeBuilder <|-- UPGMA : method of
    AgglomerativeTreeBuilder <|-- NJ : method of
    AgglomerativeTreeBuilder <|-- BioNJ : method of
    AgglomerativeTreeBuilder <|-- SLC : method of
    NJ ..> MidpointRooting : roots with
    BioNJ ..> MidpointRooting : roots with

    DistanceMatrix ..> MashDistance : gets distances from
    MashDistance ..> SketchBuilder : sketches with
    SketchBuilder ..> Kmers : encodes k-mers with
    SketchBuilder ..> KmerHasher : hashes k-mers with
```

[^banner]: Banner generated with [patorjk.com's Text to ASCII Art Generator](https://patorjk.com/software/taag/).