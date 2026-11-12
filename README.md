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

escher_layout.py:
Geometric layout optimisation, including rotations, reflections, collision avoidance, and reaction-line crossing detection.

escher_vmh.py:
VMH annotation functionality used optionally by the automatic merging workflow.
