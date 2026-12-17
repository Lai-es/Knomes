import Phylogeny.PhylogenyLauncher;
import IO.Input;
import IO.Output;

import java.io.IOException;

import static Phylogeny.PhylogenyLauncher.Method.*;

/**
 * Main entrypoint for launching the analysis,
 * calls every sub-task here and coordinates everything
 */
public class Main {
    public static void main(String[] args) throws IOException {
        var taxa = Input.readFasta("./example.fasta");

        String outputFolder = "output";
        if (outputFolder.endsWith("/")) {
            outputFolder = outputFolder.substring(0, outputFolder.length()-1);
        }

        Output.createOutputDir(outputFolder);
        String phylipLocation = outputFolder + "/distances.phylip";

        PhylogenyLauncher.Tree tree = PhylogenyLauncher.computePhylogeny(phylipLocation, taxa, false, SLC, false);

        //write the output to the specified folder
        Output.writeOutput(outputFolder, tree);
    }
}
