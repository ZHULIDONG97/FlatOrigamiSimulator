% Recompute the final fold-angle errors for the twelve flat-folding cases.
clear
clc

%% Choose the final-step control set
% "both" also checks the intermediate Mars set of 65 creases.
% Use "retained" or "expanded" to run only one column of Table 1.
mode = "both";

%% Start each solve at the saved penultimate state
[runs,paired] = verify_table1(mode);
if mode == "both"
    disp(paired)
    disp(runs(runs.Run=="rim65",{'Case','Controls','EtaDeg','WrongMV'}))
else
    disp(runs(:,{'Case','Step','Controls','EtaDeg','WrongMV'}))
end
