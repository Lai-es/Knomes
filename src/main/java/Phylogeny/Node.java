package Phylogeny;

import java.util.Collections;
import java.util.LinkedList;
import java.util.List;

/**
 * @author Elias Riedling
 */
public class Node {

    public static class Edge {
        private final Node target;
        private double length;

        public Edge(Node target, double length) {
            this.target = target;
            this.length = length;
        }

        public Node getTarget() { return target; }
        public double getLength() { return length; }
        public void setLength(double length) { this.length = length; }
    }

    private final String label; // null or empty for internal nodes
    private final List<Edge> edges = new LinkedList<>();

    public Node(String label) {
        this.label = label;
    }

    public String getLabel() { return label; }

    public List<Edge> getEdges() { return Collections.unmodifiableList(edges); }

    public boolean isLeaf() { return edges.size() <= 1; }

    /** Adds an undirected edge: it appears in both nodes' edge lists. */
    public static void connect(Node a, Node b, double length) {
        a.edges.add(new Edge(b, length));
        b.edges.add(new Edge(a, length));
    }

    /** Removes the edge between a and b for splitting an edge when midpoint-rooting or when cutting the SLC-tree at a threshold */
    public static void disconnect(Node a, Node b) {
        a.edges.removeIf(e -> e.target == b);
        b.edges.removeIf(e -> e.target == a);
    }
}
