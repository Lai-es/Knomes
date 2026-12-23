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
        var taxa = Input.readFasta("example.fasta.gz");
        PhylogenyLauncher.Method method = UPGMA;

        String outputFolder = "output";
        if (!outputFolder.endsWith("/")) { //ensure output folder always ends with a /, required by output
            outputFolder = outputFolder + "/";
        }

        Output.createOutputDir(outputFolder);

        PhylogenyLauncher.Tree tree = PhylogenyLauncher.computePhylogeny(outputFolder, taxa, false, method, false);

        //write the output to the specified folder
        Output.writeOutput(outputFolder, tree);
    }
}
