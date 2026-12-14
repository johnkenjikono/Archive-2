import java.io.File;

import ecosim.Logger;
import ecosim.MainVariables;
import ecosim.Simulation;

/**
 *  Run chosen steps of Ecotype Simulation on their own (steps/ecosim_steps.py compiles and starts this).
 *
 *  EcoSim's own command line always runs the fit, the three confidence intervals and the demarcation
 *  together, on a saved project too. The rarefaction needs hundreds of demarcations and no interval, and
 *  then the intervals of the one result that is kept. EcoSim's classes can run each step by itself; this
 *  calls them in the order EcoSim does and changes nothing in them.
 *
 *    prepare      FASTA TREE OUT [threads]   read the alignment's length and outgroup and the tree, bin the tree
 *    fit          PROJECT OUT [threads]      starting estimate, hillclimb and demarcation (no intervals)
 *    demarcation  PROJECT OUT [threads]      the demarcation only, with the fit the project holds
 *    intervals    PROJECT OUT [threads]      the three confidence intervals of the fit the project holds
 *
 *  PROJECT and OUT are EcoSim's own XML save files. Exit status 0 only when the steps ran and OUT was saved.
 */
public class EcoSimSteps {
    public static void main (String[] args) {
        int status = 1;
        MainVariables mainVariables = null;
        try {
            String mode = args[0];
            boolean prepare = mode.equals ("prepare");
            int next = prepare ? 3 : 2;
            File output = new File (args[next]);
            Logger log = new Logger ();
            log.addListener (new Logger.Listener () {
                public void textAppended (String text) {
                    System.out.print (text);
                }
            });
            mainVariables = new MainVariables ();
            if (args.length > next + 1) {
                mainVariables.setNumberThreads (Integer.parseInt (args[next + 1]));
            }
            Simulation simulation = new Simulation (log, mainVariables);
            if (prepare) {
                mainVariables.setSequenceFile (new File (args[1]));
                if (! simulation.loadSequenceFile ()) {
                    throw new IllegalStateException ("the sequence file could not be read");
                }
                mainVariables.setPhylogenyFile (new File (args[2]));
                simulation.loadTreeFile ();
                if (! simulation.treeLoaded ()) {
                    throw new IllegalStateException ("the tree could not be read");
                }
                simulation.runBinning ();
            }
            else {
                simulation.loadProjectFile (new File (args[1]));
                if (! simulation.treeLoaded ()) {
                    throw new IllegalStateException ("the project holds no tree");
                }
                if (mode.equals ("fit")) {
                    simulation.runParameterEstimate ();
                    simulation.runHillclimbing ();
                }
                if (! simulation.hillclimbHasRun ()) {
                    throw new IllegalStateException ("there is no fit to work from");
                }
                if (mode.equals ("intervals")) {
                    simulation.runConfidenceIntervals ();
                }
                else if (mode.equals ("fit") || mode.equals ("demarcation")) {
                    simulation.runDemarcation ();
                }
                else {
                    throw new IllegalArgumentException ("unknown mode " + mode);
                }
            }
            simulation.saveProjectFile (output);
            status = 0;
        }
        catch (Throwable problem) {
            System.out.println ("EcoSimSteps failed: " + problem);
        }
        if (mainVariables != null) {
            // EcoSim's work folder for this run, which it makes anew for every process: removed after a
            // step that failed as well.
            mainVariables.exit ();
        }
        System.exit (status);
    }
}
