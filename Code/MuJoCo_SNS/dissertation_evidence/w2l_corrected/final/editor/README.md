# Li walker · Stage 5 final controller

[Full bilateral circuit](Li_bilateral.svg) · [Crossed pathways](Li_crossed_RG.svg) · [Settings for the 30 s planar trial](../settings.json)

The bilateral circuit contains 100 neurons and 208 synapses, with 114 excitatory and 94 inhibitory connections. These files use the final conductances for `long_plane_thresh_3_08`. Each smaller view includes every synapse with both ends in that view. The views overlap.

## Open a drawing

In [Connectome Block Editor v3.3](/D:/GitHub/Bipedal_Robot/Code/MuJoCo_SNS/spinal/connectome_block_editor.html), click **+** for a blank tab. **Load JSON from file…** replaces the active tab. Choose a drawing below and click **Fit**. Zoom in or double-click a layer to focus on it.

| Circuit | Load in editor | Preview | Neurons | Synapses |
|---|---|---|---:|---:|
| Complete bilateral network | [JSON](Li_bilateral.json) | [SVG](Li_bilateral.svg) | 100 | 208 |
| Rhythm generators and commissural interneurons | [JSON](Li_crossed_RG.json) | [SVG](Li_crossed_RG.svg) | 12 | 20 |
| Foot contact and commissural pathways | [JSON](Li_contact_commissural.json) | [SVG](Li_contact_commissural.svg) | 28 | 50 |
| Left muscle feedback to rhythm generation and pattern formation | [JSON](Li_RG_PF_left.json) | [SVG](Li_RG_PF_left.svg) | 16 | 30 |
| Right muscle feedback to rhythm generation and pattern formation | [JSON](Li_RG_PF_right.json) | [SVG](Li_RG_PF_right.svg) | 16 | 30 |

## Trace the change

Start with the [crossed pathways](Li_crossed_RG.svg). The left extensor rhythm generator (RG) excites its commissural interneuron (CIN) at 1 µS. The connection marked **C** excites the **right extensor RG interneuron** at 0.08 µS (+8 mV reversal). That interneuron inhibits the right flexor half-center at 4 µS. The right-to-left path is symmetric. These two C connections replace the previous direct inhibition of the opposite extensor half-centers. Each flexor CIN still inhibits the opposite flexor half-center at 3 µS.

An open triangle marks excitation and a black dot marks inhibition. Values are maximum conductances in µS. The [synapse key](synapses_key.csv) maps each letter to a setting and gives exact conductances, reversal potentials, thresholds, and saturation levels. Its `settings_gain` column also identifies the motor synapses that the [source table](../synapses.csv) calls “inherited” even when their conductances were fitted. The [cell key](cells_key.csv) explains the labels. In this network “Ia IN” is an afferent input and “Ia” is a reciprocal inhibitory interneuron.

## Verification

Run `node export.cjs` then `node verify.cjs` here. The [checks](verification.json) compare all 100 cells and 208 synapses with the source CSV files. All 28 named gains match their 82 synapses. In Node.js the local editor loaded, drew, and serialized each file with all labels, signs, gains, groups, and routes preserved. Only editor-generated IDs were excluded. The test used an in-memory SVG adapter and did not exercise browser storage or interaction. The drawings omit the neural equations, input scaling, and mechanics. Editing a drawing leaves the simulation unchanged.
