Thank you for visiting our github! Please find a collection of programs used to generate all figures and carry out all analyses





Extended Data Figure 1



Figure 1)


HDWGCNAMarriage_Updated_WithoutAncillaryPipeline

This runs almost all of the analyses depicted in figure 1. It goes through the initial harmonization of the ALS, PD and AD datasets 
and then proceeds with HDWGCNA and the xgboost analyses. This is figure 1B,1C,1E, and 1F.the xgboost analyses are in Extended Data Figure 2


pseudoTimeMarriageScript runs pseudotime analysis on joint cell object it is used to generate figures
1G, 1H, and 1I


BrownModule_TestTrifecta

This code generates the joint module stability tests covered in Extended Data Figure 3
there is an additional "leave one out analysis" that was not covered in the paper



Figure 2)

ALS_Analysis_v1, PD_Analysis_v2, and SEA-AD_Analysis_v2 all output the analysis scripts used for the initial processing and harmonization 
of our pan neurodegenerative dataset. These scripts also carry out the DEG analyses that are presented in supplementary Figure 6

Fig_Lollipop_SharedUp_BP carries out the semantic reduction and go term analyses presented in supp figure 6

Fig_UMAP_GPNMBPos_ALlCells outputs 

goTerm_andVennMaker_Cluster6 makes the venn diagrams from figure 2D

FigPanelDamModules makes the heatmap shown in figure 2G

Fig_GPNMBPos_by_Cluster outputs everything for the right panels in extendedData Figure 5

Fig_MetaVolcano makes the metavolcano presented in Figure 2E


Figure_3_5

GLME_ABETA, GLME_aSyn, GLME_Lipids, GLME_Zymo all were the first run of the statistics 
used in Figure 5 (lipids) as well as Figure 3 (Uptake)


Figure_4 
ScratchTrackMain is the chemotaxis analysis pipeline containing both global and single cell metric
video analysis tools
It is run with the helper functions 
ChemotaxisVideoFigureGlean
DrawScratch, which generates a gui for the user to define the scratch boundary
and scratchMaskMaker which carries out initial binarization

ScratchTrackANalyzeJointAnalysis Carries out statistical testing and plotting



Figure 6_7


Figure 6 and Figure 7)

Make_ClinicalFigures makes the clinical and genetic association panels for Figure 6 and most of Figure 7, plus the 
supplementary SEA-AD pathology by genotype panel. 

Run Make_Figure7_tables.R and the two *_Clinical_Build.R scripts first, as this script uses their outputs.
Note: output folders use the old numbering (Figure7/ = Figure 6, Figure8/ = Figure 7).

Also note that 


Make_Figure7DE generates the final versions of the heat map and statistical testing of aBeta plaque burden across the INDD cohort

SEAAD_Clinical_Build is a helper function that organizes the data appropriately

likewise AMPPD_Clinical_Build does soemthing similar with the AMPPD dataset

StatisticalTestsonAbetaEnrichment carries out the relevant tests on analyzed IHC sections presented in Figure 7G



MendeleanRandomizationWorkflow (sic... Mendelian is mispelled in the title because the first draft of this was done very late at night)

this carries out the full Mendelian Randomization analysis presented in the paper both the two arm and one arm as well as replicating associated figures


MakeSuppTables8_9 generates and brings together all of supp tables 8 and 9 


