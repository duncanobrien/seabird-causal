############################################################################
#### Preamble ####
############################################################################

library(DiagrammeR)

############################################################################
#### Global DAG ####
############################################################################

DiagrammeR::grViz("
digraph causal {

	  # Nodes
	  node [shape = plaintext]
	  A [label = 'Population size' fontcolor = '#C00000']

	  B [label = 'Foraging\neffort' fontcolor = '#0070C0']
	  Bpl1 [label = <Foraging effort<SUB>t+1</SUB>> fontcolor = '#0070C0']

	  Mneg1 [label = <Mass<SUB>t-1</SUB>> fontcolor = '#196B24']
	  Mpl1 [label = <Mass<SUB>t+1</SUB>> fontcolor = '#196B24']
	  M [label = 'Mass' fontcolor = '#196B24']

	  BS [label = 'Breeding\nsuccess' fontcolor = '#FFC000']
	  S [label = 'Survival' fontcolor = '#FF0000']

	  Pr [label = 'Predation' shape=box style = filled fillcolor=grey fontcolor=white]

	 	C [label = 'Breeding season\nclimate' shape=box style = filled fillcolor=grey fontcolor=white]

	 	AT [label = 'Colony air\ntemperature']
	  P [label = 'Colony\nprecipitation']
	  W [label = 'Wind speed']
	 	SST [label = 'Sea surface\ntemperature']

	 	N [label = 'Nutrients' shape=box style = filled fillcolor=grey fontcolor=white]
	 	UW [label = 'Upwelling' shape=box style = filled fillcolor=grey fontcolor=white]
	  CR [label = 'Currents' shape=box style = filled fillcolor=grey fontcolor=white]

    PP [label = 'Phytoplankton\ndensity']

	 	FP [label = 'Fishing']
	  F [label = 'Breeding season\nprey availability' shape=box style = filled fillcolor=grey fontcolor=white]

	  JS [label = 'Immature\nsurvival' shape=box style = filled fillcolor=grey fontcolor=white]

	 	NBF [label = 'Non-breeding season\nprey availability' shape=box style = filled fillcolor=grey fontcolor=white]
	 	NBSST [label = 'Non-breeding season\nsea surface\ntemperature']
	 	NBS [label = 'Non-breeding season\nstorms']
	 	NBC [label = 'Non-breeding season\nclimate' shape=box style = filled fillcolor=grey fontcolor=white]

	  # Edges
	  edge [color = black,
	        arrowhead = vee,
	        style = solid]
	  rankdir = TB

	  B->M
	  B->BS
	  S->A
	  M->BS
	  M->S
	  BS->A

	  JS->A [style = dashed]

	  AT->M
	  AT->BS

	  P->BS

	  F->B [style = dashed]
	  PP->F
	  FP->F
	  UW->N [style = dashed]
	  CR->N [style = dashed]
	  CR->PP [style = dashed]
	  CR->F [style = dashed]
	  N->PP [style = dashed]
	  SST->PP
	  SST->F
	  W->F
	  W->B

	  C->P [style = dashed]
	  C->W [style = dashed]
	  C->SST [style = dashed]

	  C->AT [style = dashed]

	  NBF->S [style = dashed]
	  NBF->JS [style = dashed]
	  NBS->NBF
	  NBSST->NBF
	  NBC->NBS [style = dashed]
	  NBC->NBSST [style = dashed]

    B->Pr
	  Pr->BS [style = dashed]
	  Pr->S [style = dashed]

    subgraph cluster_1 {
		  node [style=filled];
	    M->Mpl1
	    M->Bpl1
	    Bpl1->Mpl1
      color=black
      style=dotted;
     {rank = same; Mpl1; Bpl1;};

    }

    subgraph cluster_2 {
		  node [style=filled];
	     Mneg1->B
	     Mneg1->M
      color=black
      style=dotted;
      fontcolor = black
    }

    {rank = min; C; CR; NBC; UW;};
    {rank = same; N; SST; NBSST;};
    {rank = same; PP; FP; AT; W; NBS;};
    {rank = same; F;  P; NBF; };
    {rank = same; Pr; };
    {rank = same; B; M; BS; JS;};
    {rank = same; S; A;};


	  # Graph
	  graph [overlap = true, fontsize = 10]

	}") |>
  DiagrammeRsvg::export_svg() |>
  charToRaw() |>
  rsvg::rsvg_png("Results/figures/Figure1.png", width = 5000, height = 4000)

############################################################################
#### Temperature DAG Breeding success/Abundance ####
############################################################################

DiagrammeR::grViz("
digraph causal {

	  # Nodes
	  node [shape = plaintext]
	  A [label = 'Population size' fontcolor = '#C00000' shape=oval]

	  B [label = 'Foraging\neffort' fontcolor = '#EDEDED']
	  Bpl1 [label = <Foraging effort<SUB>t+1</SUB>> fontcolor = '#EDEDED']

	  Mneg1 [label = <Mass<SUB>t-1</SUB>> fontcolor = '#EDEDED']
	  Mpl1 [label = <Mass<SUB>t+1</SUB>> fontcolor = '#EDEDED']
	  M [label = 'Mass' fontcolor = '#EDEDED' shape=oval color = '#EDEDED']

	  BS [label = 'Breeding\nsuccess' fontcolor = '#FFC000' shape=oval]
	  S [label = 'Survival' fontcolor = '#EDEDED' shape=oval color = '#EDEDED']

	  Pr [label = 'Predation' shape=box style = filled fontcolor=white color = '#EDEDED' fillcolor= '#EDEDED']

	 	C [label = 'Breeding season\nclimate' shape=box style = filled fillcolor=grey fontcolor=white]

	 	AT [label = 'Colony air\ntemperature']
	  P [label = 'Colony\nprecipitation']
	  W [label = 'Wind speed']
	 	SST [label = 'Sea surface\ntemperature', shape=oval]

	 	N [label = 'Nutrients' shape=box style = filled fontcolor=white color = '#EDEDED' fillcolor= '#EDEDED']
	 	UW [label = 'Upwelling' shape=box style = filled fontcolor=white color = '#EDEDED' fillcolor= '#EDEDED']
	  CR [label = 'Currents' shape=box style = filled fontcolor=white color = '#EDEDED' fillcolor= '#EDEDED']

    PP [label = 'Phytoplankton\ndensity' fontcolor = '#EDEDED']

	 	FP [label = 'Fishing' fontcolor = '#EDEDED']
	  F [label = 'Breeding season\nprey availability' shape=box style = filled fontcolor=white color = '#EDEDED' fillcolor= '#EDEDED']

	  JS [label = 'Immature\nsurvival' shape=box style = filled fontcolor=white color = '#EDEDED' fillcolor= '#EDEDED']

	 	NBF [label = 'Non-breeding season\nprey availability' shape=box style = filled fontcolor=white color = '#EDEDED' fillcolor= '#EDEDED']
	 	NBSST [label = 'Non-breeding season\nsea surface\ntemperature' fontcolor = '#EDEDED']
	 	NBS [label = 'Non-breeding season\nstorms' fontcolor = '#EDEDED']
	 	NBC [label = 'Non-breeding season\nclimate' shape=box style = filled fontcolor=white color = '#EDEDED' fillcolor= '#EDEDED']

	  # Edges
	  edge [color = black,
	        arrowhead = vee,
	        style = solid]
	  rankdir = TB

	  B->M
	  B->BS
	  S->A
	  M->BS
	  M->S
	  BS->A

	  JS->A [style = dashed color = '#EDEDED']

	  AT->M
	  AT->BS

	  P->BS

	  F->B [style = dashed]
	  PP->F
	  FP->F [color = '#EDEDED']
	  UW->N [style = dashed color = '#EDEDED']
	  CR->N [style = dashed color = '#EDEDED']
	  CR->PP [style = dashed color = '#EDEDED']
	  CR->F [style = dashed color = '#EDEDED']
	  N->PP [style = dashed color = '#EDEDED']
	  SST->PP
	  SST->F
	  W->F
	  W->B

	  C->P [style = dashed]
	  C->W [style = dashed]
	  C->SST [style = dashed]

	  C->AT [style = dashed]

	  NBF->S [style = dashed color = '#EDEDED']
	  NBF->JS [style = dashed color = '#EDEDED']
	  NBS->NBF [color = '#EDEDED']
	  NBSST->NBF [color = '#EDEDED']
	  NBC->NBS [style = dashed color = '#EDEDED']
	  NBC->NBSST [style = dashed color = '#EDEDED']

    B->Pr
	  Pr->BS [style = dashed]
	  Pr->S [style = dashed]

    subgraph cluster_1 {
		  node [style=filled];
	    M->Mpl1 [color = '#EDEDED']
	    M->Bpl1 [color = '#EDEDED']
	    Bpl1->Mpl1 [color = '#EDEDED']
      color=black
      style=dotted;
     {rank = same; Mpl1; Bpl1;};

    }

    subgraph cluster_2 {
		  node [style=filled];
	     Mneg1->B [color = '#EDEDED']
	     Mneg1->M [color = '#EDEDED']
      color=black
      style=dotted;
      fontcolor = black
    }

    {rank = min; C; CR; NBC; UW;};
    {rank = same; N; SST; NBSST;};
    {rank = same; PP; FP; AT; W; NBS;};
    {rank = same; F;  P; NBF; };
    {rank = same; Pr; };
    {rank = same; B; M; BS; JS;};
    {rank = same; S; A;};


	  # Graph
	  graph [overlap = true, fontsize = 10]

	}") |>
  DiagrammeRsvg::export_svg() |>
  charToRaw() |>
  rsvg::rsvg_png("Results/figures/temperature_dag_bs_abun.png", width = 5000, height = 4000)

############################################################################
#### Temperature DAG Morphology/Survival ####
############################################################################

DiagrammeR::grViz("
digraph causal {

	  # Nodes
	  node [shape = plaintext]
	  A [label = 'Population size' fontcolor = '#EDEDED' shape=oval color = '#EDEDED']

	  B [label = 'Foraging\neffort' fontcolor = '#EDEDED']
	  Bpl1 [label = <Foraging effort<SUB>t+1</SUB>> fontcolor = '#EDEDED']

	  Mneg1 [label = <Mass<SUB>t-1</SUB>> fontcolor = '#EDEDED']
	  Mpl1 [label = <Mass<SUB>t+1</SUB>> fontcolor = '#EDEDED']
	  M [label = 'Mass' fontcolor = '#196B24' shape=oval]

	  BS [label = 'Breeding\nsuccess' fontcolor = '#EDEDED' shape=oval color = '#EDEDED']
	  S [label = 'Survival' fontcolor = '#FF0000' shape=oval]

	  Pr [label = 'Predation' shape=box style = filled fontcolor=white color = '#EDEDED' fillcolor= '#EDEDED']

	 	C [label = 'Breeding season\nclimate' shape=box style = filled fillcolor=grey fontcolor=white]

	 	AT [label = 'Colony air\ntemperature']
	  P [label = 'Colony\nprecipitation' fontcolor = '#EDEDED']
	  W [label = 'Wind speed']
	 	SST [label = 'Sea surface\ntemperature', shape=oval]

	 	N [label = 'Nutrients' shape=box style = filled fontcolor=white color = '#EDEDED' fillcolor= '#EDEDED']
	 	UW [label = 'Upwelling' shape=box style = filled fontcolor=white color = '#EDEDED' fillcolor= '#EDEDED']
	  CR [label = 'Currents' shape=box style = filled fontcolor=white color = '#EDEDED' fillcolor= '#EDEDED']

    PP [label = 'Phytoplankton\ndensity' fontcolor = '#EDEDED']

	 	FP [label = 'Fishing' fontcolor = '#EDEDED']
	  F [label = 'Breeding season\nprey availability' shape=box style = filled fontcolor=white color = '#EDEDED' fillcolor= '#EDEDED']

	  JS [label = 'Immature\nsurvival' shape=box style = filled fontcolor=white color = '#EDEDED' fillcolor= '#EDEDED']

	 	NBF [label = 'Non-breeding season\nprey availability' shape=box style = filled fontcolor=white color = '#EDEDED' fillcolor= '#EDEDED']
	 	NBSST [label = 'Non-breeding season\nsea surface\ntemperature' fontcolor = '#EDEDED']
	 	NBS [label = 'Non-breeding season\nstorms' fontcolor = '#EDEDED']
	 	NBC [label = 'Non-breeding season\nclimate' shape=box style = filled fontcolor=white color = '#EDEDED' fillcolor= '#EDEDED']

	  # Edges
	  edge [color = black,
	        arrowhead = vee,
	        style = solid]
	  rankdir = TB

	  B->M
	  B->BS [color = '#EDEDED']
	  S->A [color = '#EDEDED']
	  M->BS [color = '#EDEDED']
	  M->S
	  BS->A [color = '#EDEDED']

	  JS->A [style = dashed color = '#EDEDED']

	  AT->M
	  AT->BS [color = '#EDEDED']

	  P->BS [color = '#EDEDED']

	  F->B [style = dashed]
	  PP->F
	  FP->F [color = '#EDEDED']
	  UW->N [style = dashed color = '#EDEDED']
	  CR->N [style = dashed color = '#EDEDED']
	  CR->PP [style = dashed color = '#EDEDED']
	  CR->F [style = dashed color = '#EDEDED']
	  N->PP [style = dashed color = '#EDEDED']
	  SST->PP
	  SST->F
	  W->F
	  W->B

	  C->P [style = dashed color = '#EDEDED']
	  C->W [style = dashed]
	  C->SST [style = dashed]

	  C->AT [style = dashed]

	  NBF->S [style = dashed color = '#EDEDED']
	  NBF->JS [style = dashed color = '#EDEDED']
	  NBS->NBF [color = '#EDEDED']
	  NBSST->NBF [color = '#EDEDED']
	  NBC->NBS [style = dashed color = '#EDEDED']
	  NBC->NBSST [style = dashed color = '#EDEDED']

    B->Pr
	  Pr->BS [style = dashed color = '#EDEDED']
	  Pr->S [style = dashed]

    subgraph cluster_1 {
		  node [style=filled];
	    M->Mpl1 [color = '#EDEDED']
	    M->Bpl1 [color = '#EDEDED']
	    Bpl1->Mpl1 [color = '#EDEDED']
      color=black
      style=dotted;
     {rank = same; Mpl1; Bpl1;};

    }

    subgraph cluster_2 {
		  node [style=filled];
	     Mneg1->B [color = '#EDEDED']
	     Mneg1->M [color = '#EDEDED']
      color=black
      style=dotted;
      fontcolor = black
    }

    {rank = min; C; CR; NBC; UW;};
    {rank = same; N; SST; NBSST;};
    {rank = same; PP; FP; AT; W; NBS;};
    {rank = same; F;  P; NBF; };
    {rank = same; Pr; };
    {rank = same; B; M; BS; JS;};
    {rank = same; S; A;};


	  # Graph
	  graph [overlap = true, fontsize = 10]

	}") |>
  DiagrammeRsvg::export_svg() |>
  charToRaw() |>
  rsvg::rsvg_png("Results/figures/temperature_dag_morph_surv.png", width = 5000, height = 4000)

############################################################################
#### Temperature DAG Behaviour ####
############################################################################

DiagrammeR::grViz("
digraph causal {

	  # Nodes
	  node [shape = plaintext]
	  A [label = 'Population size' fontcolor = '#EDEDED']

	  B [label = 'Foraging\neffort' fontcolor = '#0070C0' shape=oval]
	  Bpl1 [label = <Foraging effort<SUB>t+1</SUB>> fontcolor = '#EDEDED']

	  Mneg1 [label = <Mass<SUB>t-1</SUB>> fontcolor = '#EDEDED']
	  Mpl1 [label = <Mass<SUB>t+1</SUB>> fontcolor = '#EDEDED']
	  M [label = 'Mass' fontcolor = '#EDEDED']

	  BS [label = 'Breeding\nsuccess' fontcolor = '#EDEDED']
	  S [label = 'Survival' fontcolor = '#EDEDED']

	  Pr [label = 'Predation' shape=box style = filled fontcolor=white color = '#EDEDED' fillcolor= '#EDEDED']

	 	C [label = 'Breeding season\nclimate' shape=box style = filled fillcolor=grey fontcolor=white]

	 	AT [label = 'Colony air\ntemperature' fontcolor = '#EDEDED']
	  P [label = 'Colony\nprecipitation' fontcolor = '#EDEDED']
	  W [label = 'Wind speed']
	 	SST [label = 'Sea surface\ntemperature', shape=oval]

	 	N [label = 'Nutrients' shape=box style = filled fontcolor=white color = '#EDEDED' fillcolor= '#EDEDED']
	 	UW [label = 'Upwelling' shape=box style = filled fontcolor=white color = '#EDEDED' fillcolor= '#EDEDED']
	  CR [label = 'Currents' shape=box style = filled fontcolor=white color = '#EDEDED' fillcolor= '#EDEDED']

    PP [label = 'Phytoplankton\ndensity' fontcolor = '#EDEDED']

	 	FP [label = 'Fishing' fontcolor = '#EDEDED']
	  F [label = 'Breeding season\nprey availability' shape=box style = filled fontcolor=white color = '#EDEDED' fillcolor= '#EDEDED']

	  JS [label = 'Immature\nsurvival' shape=box style = filled fontcolor=white color = '#EDEDED' fillcolor= '#EDEDED']

	 	NBF [label = 'Non-breeding season\nprey availability' shape=box style = filled fontcolor=white color = '#EDEDED' fillcolor= '#EDEDED']
	 	NBSST [label = 'Non-breeding season\nsea surface\ntemperature' fontcolor = '#EDEDED']
	 	NBS [label = 'Non-breeding season\nstorms' fontcolor = '#EDEDED']
	 	NBC [label = 'Non-breeding season\nclimate' shape=box style = filled fontcolor=white color = '#EDEDED' fillcolor= '#EDEDED']

	  # Edges
	  edge [color = black,
	        arrowhead = vee,
	        style = solid]
	  rankdir = TB

	  B->M [color = '#EDEDED']
	  B->BS [color = '#EDEDED']
	  S->A [color = '#EDEDED']
	  M->BS [color = '#EDEDED']
	  M->S [color = '#EDEDED']
	  BS->A [color = '#EDEDED']

	  JS->A [style = dashed color = '#EDEDED']

	  AT->M [color = '#EDEDED']
	  AT->BS [color = '#EDEDED']

	  P->BS [color = '#EDEDED']

	  F->B [style = dashed]
	  PP->F
	  FP->F [color = '#EDEDED']
	  UW->N [style = dashed color = '#EDEDED']
	  CR->N [style = dashed color = '#EDEDED']
	  CR->PP [style = dashed color = '#EDEDED']
	  CR->F [style = dashed color = '#EDEDED']
	  N->PP [style = dashed color = '#EDEDED']
	  SST->PP
	  SST->F
	  W->F
	  W->B

	  C->P [style = dashed color = '#EDEDED']
	  C->W [style = dashed]
	  C->SST [style = dashed]

	  C->AT [style = dashed color = '#EDEDED']

	  NBF->S [style = dashed color = '#EDEDED']
	  NBF->JS [style = dashed color = '#EDEDED']
	  NBS->NBF [color = '#EDEDED']
	  NBSST->NBF [color = '#EDEDED']
	  NBC->NBS [style = dashed color = '#EDEDED']
	  NBC->NBSST [style = dashed color = '#EDEDED']

    B->Pr [color = '#EDEDED']
	  Pr->BS [style = dashed color = '#EDEDED']
	  Pr->S [style = dashed color = '#EDEDED']

    subgraph cluster_1 {
		  node [style=filled];
	    M->Mpl1 [color = '#EDEDED']
	    M->Bpl1 [color = '#EDEDED']
	    Bpl1->Mpl1 [color = '#EDEDED']
      color=black
      style=dotted;
     {rank = same; Mpl1; Bpl1;};

    }

    subgraph cluster_2 {
		  node [style=filled];
	     Mneg1->B [color = '#EDEDED']
	     Mneg1->M [color = '#EDEDED']
      color=black
      style=dotted;
      fontcolor = black
    }

    {rank = min; C; CR; NBC; UW;};
    {rank = same; N; SST; NBSST;};
    {rank = same; PP; FP; AT; W; NBS;};
    {rank = same; F;  P; NBF; };
    {rank = same; Pr; };
    {rank = same; B; M; BS; JS;};
    {rank = same; S; A;};


	  # Graph
	  graph [overlap = true, fontsize = 10]

	}") |>
  DiagrammeRsvg::export_svg() |>
  charToRaw() |>
  rsvg::rsvg_png("Results/figures/temperature_dag_behav.png", width = 5000, height = 4000)

############################################################################
#### Fishing DAG  ####
############################################################################

DiagrammeR::grViz("
digraph causal {

	  # Nodes
	  node [shape = plaintext]
	  A [label = 'Population size' fontcolor = '#C00000' shape=oval]

	  B [label = 'Foraging\neffort' fontcolor = '#0070C0' shape=oval]
	  Bpl1 [label = <Foraging effort<SUB>t+1</SUB>> fontcolor = '#EDEDED']

	  Mneg1 [label = <Mass<SUB>t-1</SUB>> fontcolor = '#EDEDED']
	  Mpl1 [label = <Mass<SUB>t+1</SUB>> fontcolor = '#EDEDED']
	  M [label = 'Mass' fontcolor = '#196B24' shape=oval]

	  BS [label = 'Breeding\nsuccess' fontcolor = '#FFC000' shape=oval]
	  S [label = 'Survival' fontcolor = '#FF0000' shape=oval]

	  Pr [label = 'Predation' shape=box style = filled fontcolor=white color = '#EDEDED' fillcolor= '#EDEDED']

	 	C [label = 'Breeding season\nclimate' shape=box style = filled fontcolor=white color = '#EDEDED' fillcolor= '#EDEDED']

	 	AT [label = 'Colony air\ntemperature' fontcolor = '#EDEDED']
	  P [label = 'Colony\nprecipitation' fontcolor = '#EDEDED']
	  W [label = 'Wind speed' fontcolor = '#EDEDED']
	 	SST [label = 'Sea surface\ntemperature' fontcolor = '#EDEDED']

	 	N [label = 'Nutrients' shape=box style = filled fontcolor=white color = '#EDEDED' fillcolor= '#EDEDED']
	 	UW [label = 'Upwelling' shape=box style = filled fontcolor=white color = '#EDEDED' fillcolor= '#EDEDED']
	  CR [label = 'Currents' shape=box style = filled fontcolor=white color = '#EDEDED' fillcolor= '#EDEDED']

    PP [label = 'Phytoplankton\ndensity' fontcolor = '#EDEDED']

	 	FP [label = 'Fishing' shape=oval]
	  F [label = 'Breeding season\nprey availability' shape=box style = filled fontcolor=white color = '#EDEDED' fillcolor= '#EDEDED']

	  JS [label = 'Immature\nsurvival' shape=box style = filled fontcolor=white color = '#EDEDED' fillcolor= '#EDEDED']

	 	NBF [label = 'Non-breeding season\nprey availability' shape=box style = filled fontcolor=white color = '#EDEDED' fillcolor= '#EDEDED']
	 	NBSST [label = 'Non-breeding season\nsea surface\ntemperature' fontcolor = '#EDEDED']
	 	NBS [label = 'Non-breeding season\nstorms' fontcolor = '#EDEDED']
	 	NBC [label = 'Non-breeding season\nclimate' shape=box style = filled fontcolor=white color = '#EDEDED' fillcolor= '#EDEDED']

	  # Edges
	  edge [color = black,
	        arrowhead = vee,
	        style = solid]
	  rankdir = TB

	  B->M
	  B->BS
	  S->A
	  M->BS
	  M->S
	  BS->A

	  JS->A [style = dashed color = '#EDEDED']

	  AT->M [color = '#EDEDED']
	  AT->BS [color = '#EDEDED']

	  P->BS [color = '#EDEDED']

	  F->B [style = dashed]
	  PP->F [color = '#EDEDED']
	  FP->F
	  UW->N [style = dashed color = '#EDEDED']
	  CR->N [style = dashed color = '#EDEDED']
	  CR->PP [style = dashed color = '#EDEDED']
	  CR->F [style = dashed color = '#EDEDED']
	  N->PP [style = dashed color = '#EDEDED']
	  SST->PP [color = '#EDEDED']
	  SST->F [color = '#EDEDED']
	  W->F [color = '#EDEDED']
	  W->B [color = '#EDEDED']

	  C->P [style = dashed color = '#EDEDED']
	  C->W [style = dashed color = '#EDEDED']
	  C->SST [style = dashed color = '#EDEDED']

	  C->AT [style = dashed color = '#EDEDED']

	  NBF->S [style = dashed color = '#EDEDED']
	  NBF->JS [style = dashed color = '#EDEDED']
	  NBS->NBF [color = '#EDEDED']
	  NBSST->NBF [color = '#EDEDED']
	  NBC->NBS [style = dashed color = '#EDEDED']
	  NBC->NBSST [style = dashed color = '#EDEDED']

    B->Pr
	  Pr->BS [style = dashed]
	  Pr->S [style = dashed]

    subgraph cluster_1 {
		  node [style=filled];
	    M->Mpl1 [color = '#EDEDED']
	    M->Bpl1 [color = '#EDEDED']
	    Bpl1->Mpl1 [color = '#EDEDED']
      color=black
      style=dotted;
     {rank = same; Mpl1; Bpl1;};

    }

    subgraph cluster_2 {
		  node [style=filled];
	     Mneg1->B [color = '#EDEDED']
	     Mneg1->M [color = '#EDEDED']
      color=black
      style=dotted;
      fontcolor = black
    }

    {rank = min; C; CR; NBC; UW;};
    {rank = same; N; SST; NBSST;};
    {rank = same; PP; FP; AT; W; NBS;};
    {rank = same; F;  P; NBF; };
    {rank = same; Pr; };
    {rank = same; B; M; BS; JS;};
    {rank = same; S; A;};


	  # Graph
	  graph [overlap = true, fontsize = 10]

	}") |>
  DiagrammeRsvg::export_svg() |>
  charToRaw() |>
  rsvg::rsvg_png("Results/figures/fishing_dag.png", width = 5000, height = 4000)

############################################################################
#### Storm DAG ####
############################################################################

DiagrammeR::grViz("
digraph causal {

	  # Nodes
	  node [shape = plaintext]
	  A [label = 'Population size' fontcolor = '#C00000' shape=oval]

	  B [label = 'Foraging\neffort' fontcolor = '#EDEDED']
	  Bpl1 [label = <Foraging effort<SUB>t+1</SUB>> fontcolor = '#EDEDED']

	  Mneg1 [label = <Mass<SUB>t-1</SUB>> fontcolor = '#EDEDED']
	  Mpl1 [label = <Mass<SUB>t+1</SUB>> fontcolor = '#EDEDED']
	  M [label = 'Mass' fontcolor = '#EDEDED']

	  BS [label = 'Breeding\nsuccess' fontcolor = '#EDEDED']
	  S [label = 'Survival' fontcolor = '#FF0000' shape=oval]

	  Pr [label = 'Predation' shape=box style = filled fontcolor=white color = '#EDEDED' fillcolor= '#EDEDED']

	 	C [label = 'Breeding season\nclimate' shape=box style = filled fontcolor=white color = '#EDEDED' fillcolor= '#EDEDED']

	 	AT [label = 'Colony air\ntemperature' fontcolor = '#EDEDED']
	  P [label = 'Colony\nprecipitation' fontcolor = '#EDEDED']
	  W [label = 'Wind speed' fontcolor = '#EDEDED']
	 	SST [label = 'Sea surface\ntemperature' fontcolor = '#EDEDED']

	 	N [label = 'Nutrients' shape=box style = filled fontcolor=white color = '#EDEDED' fillcolor= '#EDEDED']
	 	UW [label = 'Upwelling' shape=box style = filled fontcolor=white color = '#EDEDED' fillcolor= '#EDEDED']
	  CR [label = 'Currents' shape=box style = filled fontcolor=white color = '#EDEDED' fillcolor= '#EDEDED']

    PP [label = 'Phytoplankton\ndensity' fontcolor = '#EDEDED']

	 	FP [label = 'Fishing' fontcolor = '#EDEDED']
	  F [label = 'Breeding season\nprey availability' shape=box style = filled fontcolor=white color = '#EDEDED' fillcolor= '#EDEDED']

	  JS [label = 'Immature\nsurvival' shape=box style = filled fillcolor=grey fontcolor=white]

	 	NBF [label = 'Non-breeding season\nprey availability' shape=box style = filled fillcolor=grey fontcolor=white]
	 	NBSST [label = 'Non-breeding season\nsea surface\ntemperature']
	 	NBS [label = 'Non-breeding season\nstorms' shape = oval]
	 	NBC [label = 'Non-breeding season\nclimate' shape=box style = filled fillcolor=grey fontcolor=white]

	  # Edges
	  edge [color = black,
	        arrowhead = vee,
	        style = solid]
	  rankdir = TB

	  B->M [color = '#EDEDED']
	  B->BS [color = '#EDEDED']
	  S->A
	  M->BS [color = '#EDEDED']
	  M->S [color = '#EDEDED']
	  BS->A [color = '#EDEDED']

	  JS->A [style = dashed]

	  AT->M [color = '#EDEDED']
	  AT->BS [color = '#EDEDED']

	  P->BS [color = '#EDEDED']

	  F->B [style = dashed color = '#EDEDED']
	  PP->F [color = '#EDEDED']
	  FP->F [color = '#EDEDED']
	  UW->N [style = dashed color = '#EDEDED']
	  CR->N [style = dashed color = '#EDEDED']
	  CR->PP [style = dashed color = '#EDEDED']
	  CR->F [style = dashed color = '#EDEDED']
	  N->PP [style = dashed color = '#EDEDED']
	  SST->PP [color = '#EDEDED']
	  SST->F [color = '#EDEDED']
	  W->F [color = '#EDEDED']
	  W->B [color = '#EDEDED']

	  C->P [style = dashed color = '#EDEDED']
	  C->W [style = dashed color = '#EDEDED']
	  C->SST [style = dashed color = '#EDEDED']

	  C->AT [style = dashed color = '#EDEDED']

	  NBF->S [style = dashed]
	  NBF->JS [style = dashed]
	  NBS->NBF
	  NBSST->NBF
	  NBC->NBS [style = dashed]
	  NBC->NBSST [style = dashed]

    B->Pr [color = '#EDEDED']
	  Pr->BS [style = dashed color = '#EDEDED']
	  Pr->S [style = dashed color = '#EDEDED']

    subgraph cluster_1 {
		  node [style=filled];
	    M->Mpl1 [color = '#EDEDED']
	    M->Bpl1 [color = '#EDEDED']
	    Bpl1->Mpl1 [color = '#EDEDED']
      color=black
      style=dotted;
     {rank = same; Mpl1; Bpl1;};

    }

    subgraph cluster_2 {
		  node [style=filled];
	     Mneg1->B [color = '#EDEDED']
	     Mneg1->M [color = '#EDEDED']
      color=black
      style=dotted;
      fontcolor = black
    }

    {rank = min; C; CR; NBC; UW;};
    {rank = same; N; SST; NBSST;};
    {rank = same; PP; FP; AT; W; NBS;};
    {rank = same; F;  P; NBF; };
    {rank = same; Pr; };
    {rank = same; B; M; BS; JS;};
    {rank = same; S; A;};


	  # Graph
	  graph [overlap = true, fontsize = 10]

	}") |>
  DiagrammeRsvg::export_svg() |>
  charToRaw() |>
  rsvg::rsvg_png("Results/figures/storm_dag.png", width = 5000, height = 4000)
