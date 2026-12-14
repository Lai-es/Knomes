import Phylogeny.PhylogenyLauncher;
import Input.Input;

import java.io.IOException;

import static Phylogeny.PhylogenyLauncher.Method.*;

/**
 * Main entrypoint for launching the analysis,
 * calls every sub-task here and coordinates everything
 */
public class Main {
    public static void main(String[] args) throws IOException {
        var taxa = Input.readFasta("./example.fasta");

        PhylogenyLauncher.Tree tree = PhylogenyLauncher.computePhylogeny(taxa, false, UPGMA, false);
        System.out.println(tree.asciiTrees());
        System.out.println(tree.newicks());
    }
}
