# Editing the motor pathways

The signed connections and parameters correspond to three independent models. The W2L figure is a selection of one walker's knee pathways. The two reflex figures are complete neural circuits for single-joint demonstrations, each with its own mechanical and sensory signals.

## W2L

Open [W2L_B.sns.json](W2L_B.sns.json) in the Connectome Editor. The two blue connections identify PF excitation of the corresponding Ia inhibitory interneuron. The white triangles meet the target along the wide side. Black circles mark inhibitory synapses. Red arrows carry commands or measurements.

The [publication PDF](W2L_B.pdf) and [SVG](W2L_B.svg) use the node locations and connection paths from that project. The [export](w2l.py) starts with the earlier project in the Dec14_Review folder, retains its synapses, moves the MNs and muscles below the interneurons, and calls the native editor geometry code through [editor.cjs](editor.cjs). Work on a copy if changing the project. Running the export recreates the project file from the earlier drawing.

## Knee and elbow

Change to this folder in MATLAB. Start the knee and arm editors with the following commands.

~~~matlab
knee = open_reflex('knee');
arm = open_reflex('arm_ii');
~~~

Select a cell or a connection to inspect its parameters. The accompanying MATLAB class adds a fixed publication layout and draws the mechanical signals surrounding the neural circuit. Edit labels and locations in [ReflexCanvas.m](ReflexCanvas.m). The two input files are [knee.json](knee.json) and [arm_ii.json](arm_ii.json). Save JSON exports the neural parameters. It does not update the physical model or an existing simulation record. Close both editors and start a fresh MATLAB session before rebuilding the figures with `export_reflexes`. That function validates the identities, neuron and synapse parameters, count of every sign, orientation of excitatory terminals, and receptor count.

The [knee](knee_sns_gui.pdf) has one motor neuron for each muscle. The five connections to each vastus MN are drawn separately at the MN, with a shared line and junctions for each common input. Each muscle has its own spindle and Golgi tendon organ (GTO). The mean afferent current is computed separately for Ia, II, and Ib across the three vasti. The [elbow](arm_ii_sns_gui.pdf) includes a separate II input, reciprocal inhibition through Ia and II interneurons, and an inhibitory Ib synapse directly onto the motor neuron on the same side.

The [verification record](verify.log) counts all pathways and identifies the five shared inputs to the vasti. The previous research exports, simulation models, quantitative results, and desktop shortcuts remain intact.
