package Phylogeny;

import java.util.ArrayDeque;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.Deque;
import java.util.List;

/** Draws a horizontally centered tree for up to 100 taxa
 * @author Anthropic Claude Sonnet 5.5
 */
public class TreeDrawer {

    private static final int WIDTH = 150;
    private static final int HEIGHT = 100;
    private static final int MAX_STEP = 8; // max columns per tree level

    // Connection flags of a grid cell
    private static final int UP = 1, DOWN = 2, LEFT = 4, RIGHT = 8;

    // Indexed by the UP|DOWN|LEFT|RIGHT bitmask
    private static final char[] GLYPHS = {
            ' ', '│', '│', '│',   //  0-3 : none, up, down, up+down
            '─', '┘', '┐', '┤',   //  4-7 : left, up+left, down+left, up+down+left
            '─', '└', '┌', '├',   //  8-11: right, up+right, down+right, up+down+right
            '─', '┴', '┬', '┼'    // 12-15: left+right, up+left+right, down+left+right, all
    };

    private static int[][] links;    // connection flags per cell
    private static char[][] labels;  // leaf label characters per cell
    private static int colStep;      // columns per depth level
    private static int leafCol;      // column where every leaf's line ends; labels start one column after it
    private static int nextLeaf;     // index of the next leaf to place

    /** Draws the tree below {@code root} as a centered tree and returns it as a string */
    public static String draw(Node root) {
        // Pass 1: leaves, max depth, longest leaf label
        int[] stats = new int[3];
        collectStats(root, stats);
        int leaves = stats[0], maxDepth = stats[1], maxLabel = stats[2];

        if (leaves > HEIGHT) {
            return "Tree has " + leaves + " leaves, but only " + HEIGHT + " rows are available for drawing, skipping drawing";
        }
        if (maxDepth >= WIDTH) {
            return "Tree is " + maxDepth + " levels deep, but only " + WIDTH + " columns are available for the branches, skipping drawing";
        }

        // WIDTH only limits the branches, labels are added on top
        colStep = (maxDepth == 0) ? 1 : Math.clamp((WIDTH - 1) / maxDepth, 1, MAX_STEP);
        leafCol = maxDepth * colStep;
        int totalWidth = leafCol + 1 + maxLabel;

        links = new int[leaves][totalWidth];
        labels = new char[leaves][totalWidth];
        for (char[] row : labels) Arrays.fill(row, ' ');

        // Pass 2: draw
        nextLeaf = 0;
        place(root);

        StringBuilder sb = new StringBuilder();
        sb.append("Phylogenetic tree on the cluster of size ").append(leaves).append(":\n\n");
        for (int r = 0; r < leaves; r++) {
            StringBuilder line = new StringBuilder();
            for (int c = 0; c < totalWidth; c++) {
                line.append(labels[r][c] != ' ' ? labels[r][c] : GLYPHS[links[r][c]]);
            }
            sb.append(line.toString().stripTrailing());
            if (r < leaves - 1) sb.append('\n');
        }
        return sb.append("\n\n").toString();
    }

    /** Draws the subtree and returns the row where this node attaches. */
    private static int place(Node node) {
        Deque<PlacementFrame> stack = new ArrayDeque<>();
        stack.push(new PlacementFrame(node, null, 0));
        int rootRow = -1;

        while (!stack.isEmpty()) {
            PlacementFrame frame = stack.peek();
            if (frame.children.isEmpty()) {
                int row = nextLeaf++;
                String label = labelOf(frame.node);
                for (int i = 0; i < label.length(); i++) {
                    putLabel(row, leafCol + 1 + i, label.charAt(i));
                }
                finishPlacement(stack, row);
                if (stack.isEmpty()) {
                    rootRow = row;
                }
            } else if (frame.nextChild < frame.children.size()) {
                Node child = frame.children.get(frame.nextChild++);
                stack.push(new PlacementFrame(child, frame.node, frame.depth + 1));
            } else {
                int first = frame.rows[0], last = frame.rows[frame.rows.length - 1];
                for (int r = first; r <= last; r++) {
                    int bits = 0;
                    if (r > first) bits |= UP;
                    if (r < last) bits |= DOWN;
                    link(r, frame.col, bits);
                }

                for (int i = 0; i < frame.children.size(); i++) {
                    boolean childIsLeaf = children(frame.children.get(i), frame.node).isEmpty();
                    int stop = childIsLeaf ? leafCol : frame.col + colStep;
                    link(frame.rows[i], frame.col, RIGHT);
                    for (int c = frame.col + 1; c < stop; c++) {
                        link(frame.rows[i], c, LEFT | RIGHT);
                    }
                    if (!childIsLeaf) {
                        link(frame.rows[i], stop, LEFT);
                    }
                }
                int row = (first + last) / 2;
                finishPlacement(stack, row);
                if (stack.isEmpty()) {
                    rootRow = row;
                }
            }
        }
        return rootRow;
    }

    private static void finishPlacement(Deque<PlacementFrame> stack, int row) {
        stack.pop();
        if (!stack.isEmpty()) {
            PlacementFrame parent = stack.peek();
            parent.rows[parent.nextChild - 1] = row;
        }
    }

    private static class PlacementFrame {
        private final Node node;
        private final int depth;
        private final int col;
        private final List<Node> children;
        private final int[] rows;
        private int nextChild;

        private PlacementFrame(Node node, Node parent, int depth) {
            this.node = node;
            this.depth = depth;
            this.col = depth * colStep;
            this.children = children(node, parent);
            this.rows = new int[children.size()];
        }
    }

    /** Adds connection flags to a cell (OR, so draw order doesn't matter). */
    private static void link(int row, int col, int bits) {
        if (bits == 0 || row < 0 || row >= links.length || col < 0 || col >= links[row].length) return;
        links[row][col] |= bits;
    }

    private static void putLabel(int row, int col, char ch) {
        if (row < 0 || row >= labels.length || col < 0 || col >= labels[row].length) return;
        labels[row][col] = ch;
    }

    private static void collectStats(Node root, int[] stats) {
        Deque<NodeDepth> stack = new ArrayDeque<>();
        stack.push(new NodeDepth(root, null, 0));
        while (!stack.isEmpty()) {
            NodeDepth current = stack.pop();
            Node node = current.node();
            stats[1] = Math.max(stats[1], current.depth());
            List<Node> kids = children(node, current.parent());
            if (kids.isEmpty()) {
                stats[0]++;
                stats[2] = Math.max(stats[2], labelOf(node).length());
                continue;
            }
            for (int i = kids.size() - 1; i >= 0; i--) {
                stack.push(new NodeDepth(kids.get(i), node, current.depth() + 1));
            }
        }
    }

    private record NodeDepth(Node node, Node parent, int depth) {}

    /** Neighbours except the one we came from (the edges are undirected). */
    private static List<Node> children(Node node, Node parent) {
        List<Node> result = new ArrayList<>();
        for (Node.Edge e : node.getEdges()) {
            if (e.getTarget() != parent) result.add(e.getTarget());
        }
        return result;
    }

    private static String labelOf(Node node) {
        return node.getLabel() == null ? "" : node.getLabel();
    }
}