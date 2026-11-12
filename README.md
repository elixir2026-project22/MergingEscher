# MergingEscher
Merging IMD Maps drawn in Escher into one using Recon3D COBRA model with Claude

# Escher Map Merger

A Python toolkit for combining multiple Escher metabolic pathway maps into a single integrated metabolic network map.
The toolkit identifies shared metabolites between maps, merges their corresponding network structures, and arranges the resulting maps to produce a coherent visual representation. It also supports the identification and addition of bridging reactions between otherwise disconnected pathways, optionally using a COBRA metabolic model.
Two merging approaches are available:
Manual merging: The user specifies the central map, the position of additional maps, and any bridging reactions.
Automatic merging: The toolkit analyses a collection of maps, identifies shared metabolites, determines the merging order, searches for possible bridging reactions, and optimises the resulting layout.

Features
- Merge multiple Escher JSON maps into one integrated map.
- Identify shared primary metabolites using their BiGG identifiers.
- Automatically merge shared metabolite nodes to connect pathway maps.
- Prevent conflicts between node, reaction, and segment identifiers.
- Position maps relative to one another using shared metabolites as alignment anchors.
- Optimise map orientation and placement to minimise reaction-line crossings.
- Identify potential connections between disconnected maps using a COBRA model.
- Detect duplicated reactions and possible stoichiometric inconsistencies.
- Standardise metabolite identifiers and compartment notation.
- Optionally retrieve metabolite and reaction annotations from the Virtual Metabolic Human (VMH) resource.
- Generate reports describing map connectivity, potential conflicts, and layout quality.

# Repository contents

escher_merge.py:
Core functionality for merging Escher maps, positioning maps, collapsing shared metabolites, and adding bridging reactions.

escher_merge_auto.py:
Automated analysis and merging of collections of Escher maps.

# Input formats

## Escher maps
Input maps must be Escher JSON files containing the standard two-element structure:

## Map header.
Map body, including nodes, reactions, and other drawing elements.
The scripts expect primary metabolite nodes to contain BiGG identifiers (bigg_id).

## COBRA models
The automatic merging workflow optionally accepts a COBRA/cobrapy-style JSON model.
The model is used to identify candidate reactions connecting metabolites belonging to otherwise disconnected map groups.
The current automatic bridge-selection procedure prioritises reactions with exactly one non-currency substrate and one non-currency product. More complex reactions are not automatically selected as bridges.

# Layout optimisation

By default, automatic merging uses the min-crossings layout strategy.

python escher_merge_auto.py maps/*.json \
    --layout min-crossings \
    -o merged.json

Alternatively, the simpler sides strategy places maps around the hub using the available positions (right, left, above, below).

python escher_merge_auto.py maps/*.json \
    --layout sides \
    -o merged.json

The crossing-minimisation procedure uses an approximate geometric representation of reaction segments. Consequently, the crossing count should be interpreted as a layout-quality indicator rather than a complete assessment of visual readability.

# Requirements

Python 3.
Python standard library for the core merging and layout algorithms.
escher_merge.py and escher_layout.py must be available in the same directory for the automatic workflow.
escher_vmh.py is required by the automatic workflow, including when VMH annotation options are not enabled.
No external Python packages are explicitly required by the core merging and layout algorithms.

# Output

The output is a merged Escher JSON map that can be opened and visualised using Escher-compatible tools.
The scripts also provide console reports describing:

Map connectivity.

Shared metabolites.

Reaction duplication and stoichiometric differences.

Potential compartment-related issues.

Selected bridging reactions.

Map placement and shared-metabolite merging.

Approximate reaction-line crossing counts.

An optional crossing report can be generated to identify reaction pairs whose segments intersect.

# Limitations and considerations

Shared metabolites are identified using primary metabolite BiGG identifiers.

Metabolites in different compartments are treated as distinct nodes.

Automatically identified bridging reactions are candidates based on model stoichiometry, not proof of biological connectivity in a particular physiological context.

Layout optimisation is geometric and does not guarantee an aesthetically optimal map.

Reaction-line crossings are calculated using straight-line approximations.

The automatic merging workflow uses a greedy merging order rather than an exhaustive global optimisation.

Merging maps does not independently validate the biological consistency of the resulting metabolic network.

# Intended use

This toolkit is intended to facilitate the integration and visualisation of multiple metabolic pathway maps, particularly when working with pathway-specific Escher maps that need to be combined into larger metabolic network representations.

It is designed to support metabolic network visualisation and exploratory analysis rather than replace biochemical model validation.

escher_layout.py:
Geometric layout optimisation, including rotations, reflections, collision avoidance, and reaction-line crossing detection.

escher_vmh.py:
VMH annotation functionality used optionally by the automatic merging workflow.
