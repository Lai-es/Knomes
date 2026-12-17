package IO;

import Phylogeny.PhylogenyLauncher.Tree;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Arrays;
import java.util.List;

/**
 * @author Elias Riedling
 */
public class Output {

    /** Creates a folder at the specified {@code folderLocation} */
    public static void createOutputDir(String folderLocation) throws IOException {
        Path dir = Path.of(folderLocation);
        Files.createDirectories(dir);
    }

    /** Writes the ascii-tree and newick string(s) to the specified {@code folderLocation} */
    public static void writeOutput(String folderLocation, Tree tree) throws IOException {
        List<String> newick = Arrays.asList(tree.newicks().split("\n"));
        List<String> ascii = Arrays.asList(tree.asciiTrees().split("\n"));

        Path pathNewick = Path.of(folderLocation+"/tree.newick");
        Path pathAscii = Path.of(folderLocation+"/tree_drawn.txt");

        //write to file
        Files.write(pathNewick, newick);
        Files.write(pathAscii, ascii);
    }
}
