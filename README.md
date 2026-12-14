Collection of programs used to generate all figures and carry out all analyses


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



