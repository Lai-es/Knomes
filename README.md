# Knomes

Class diagram/workflow of the genome analysis pipeline:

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
    class PhylogenyLauncher
    class DistanceMatrix
    class AgglomerativeTreeBuilder
    class UPGMA
    class NJ
    class SLC
    class MidpointRooting
    class TreeDrawer
    class MashDistance
    class SketchBuilder
    class KmerHasher
    class Kmers

    <<abstract>> AgglomerativeTreeBuilder

    Main ..> Input : reads FASTA with
    Main ..> PhylogenyLauncher : starts

    PhylogenyLauncher ..> DistanceMatrix : computes matrix with
    PhylogenyLauncher ..> AgglomerativeTreeBuilder : builds trees with
    PhylogenyLauncher ..> TreeDrawer : draws trees with

    AgglomerativeTreeBuilder <|-- UPGMA : extends
    AgglomerativeTreeBuilder <|-- NJ : extends
    AgglomerativeTreeBuilder <|-- SLC : extends
    NJ ..> MidpointRooting : roots with

    DistanceMatrix ..> MashDistance : gets distances from
    MashDistance ..> SketchBuilder : sketches with
    SketchBuilder ..> Kmers : encodes k-mers with
    SketchBuilder ..> KmerHasher : hashes k-mers with
```