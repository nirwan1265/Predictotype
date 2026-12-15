# PA/DG ratio: full candidate-gene table

All positional candidate genes from the original primary significance threshold are included. Gene-body overlap or distance ≤25 kb on sorghum NCBIv3; no functional validation is implied. Tables separate CTL-like and LIN-like predicted scores. Model agreement is not independent replication. Descriptions are copied from the GFF3, including hypothetical proteins. Zero p-values indicate numerical underflow.

[All columns and associated markers as CSV](PA_DG.csv) · [All phenotypes](../README.md)

The last column lists supporting models where both component predictions vary. A dash means support here comes only from ratios with a constant component; these rows are preserved, not promoted as additional ratio-specific evidence.

## CTL — 291 gene rows

| Gene ID | Chr | Gene interval | GFF3 annotation | Supporting models | Minimum raw p | Nearest hit distance (bp) | Models with both components variable |
|---|---|---|---|---|---|---|---|
| SORBI_3001G012300 | 1 | 1144011–1146367 | Unspecified | elastic_net, lasso | 2.64687817448104e-18 | 1842 | — |
| SORBI_3001G012400 | 1 | 1152501–1153979 | Unspecified | elastic_net, lasso | 2.64687817448104e-18 | 4292 | — |
| SORBI_3001G012500 | 1 | 1169607–1171177 | hypothetical protein | elastic_net, lasso | 2.64687817448104e-18 | 6787 | — |
| SORBI_3001G012600 | 1 | 1173739–1176242 | hypothetical protein | elastic_net, lasso | 7.73045877125702e-13 | 10919 | — |
| SORBI_3001G166750 | 1 | 13878039–13878471 | hypothetical protein | elastic_net | 3.27703172559917e-11 | 12469 | — |
| SORBI_3001G166800 | 1 | 13890658–13894277 | hypothetical protein | elastic_net | 3.27703172559917e-11 | 0 | — |
| SORBI_3001G166900 | 1 | 13900091–13906183 | hypothetical protein | elastic_net | 3.27703172559917e-11 | 9151 | — |
| SORBI_3001G167000 | 1 | 13907248–13912973 | hypothetical protein | elastic_net | 3.27703172559917e-11 | 16308 | — |
| SORBI_3001G167100 | 1 | 13911148–13917673 | hypothetical protein | elastic_net | 3.27703172559917e-11 | 20208 | — |
| SORBI_3001G196300 | 1 | 17685326–17690280 | hypothetical protein | svm | 7.68212270938028e-12 | 0 | svm |
| SORBI_3001G196400 | 1 | 17707622–17711814 | hypothetical protein | svm | 7.68212270938028e-12 | 20874 | svm |
| SORBI_3002G178101 | 2 | 55939953–55959686 | hypothetical protein | svm | 4.36279605355784e-12 | 12825 | svm |
| SORBI_3002G178400 | 2 | 55980297–55981371 | hypothetical protein | svm | 4.36279605355784e-12 | 7786 | svm |
| SORBI_3003G427600 | 3 | 73106229–73116438 | hypothetical protein | random_forest | 4.76870531618523e-11 | 13955 | random_forest |
| SORBI_3003G427700 | 3 | 73123495–73124754 | hypothetical protein | random_forest | 4.76870531618523e-11 | 5639 | random_forest |
| SORBI_3003G427800 | 3 | 73130403–73131644 | hypothetical protein | random_forest | 4.76870531618523e-11 | 10 | random_forest |
| SORBI_3003G427900 | 3 | 73136465–73137762 | hypothetical protein | random_forest | 4.76870531618523e-11 | 6072 | random_forest |
| SORBI_3003G428000 | 3 | 73138975–73146353 | hypothetical protein | random_forest | 4.76870531618523e-11 | 8582 | random_forest |
| SORBI_3003G428100 | 3 | 73146726–73152308 | hypothetical protein | random_forest | 4.76870531618523e-11 | 16333 | random_forest |
| SORBI_3004G076666 | 4 | 6293762–6307731 | hypothetical protein | xgboost | 9.73288997785353e-22 | 17879 | xgboost |
| SORBI_3004G076732 | 4 | 6327222–6327627 | hypothetical protein | xgboost | 9.73288997785353e-22 | 1612 | xgboost |
| SORBI_3004G076800 | 4 | 6333997–6334959 | hypothetical protein | xgboost | 9.73288997785353e-22 | 8387 | xgboost |
| SORBI_3004G196300 | 4 | 54744260–54747982 | hypothetical protein | lasso | 2.78263971867568e-11 | 11334 | — |
| SORBI_3004G196400 | 4 | 54748401–54751792 | hypothetical protein | lasso | 2.78263971867568e-11 | 7524 | — |
| SORBI_3004G196500 | 4 | 54753647–54755468 | hypothetical protein | lasso | 2.78263971867568e-11 | 3848 | — |
| SORBI_3004G196600 | 4 | 54759263–54761089 | hypothetical protein | lasso | 2.78263971867568e-11 | 0 | — |
| SORBI_3004G197000 | 4 | 54809282–54810114 | hypothetical protein | elastic_net, lasso | 2.90480366846695e-14 | 20908 | — |
| SORBI_3004G197100 | 4 | 54826406–54827277 | hypothetical protein | elastic_net, lasso | 2.90480366846695e-14 | 3745 | — |
| SORBI_3004G197200 | 4 | 54830879–54836804 | hypothetical protein | elastic_net, lasso | 2.90480366846695e-14 | 0 | — |
| SORBI_3004G197300 | 4 | 54843306–54844272 | hypothetical protein | elastic_net, lasso | 2.90480366846695e-14 | 12284 | — |
| SORBI_3004G197400 | 4 | 54844528–54853373 | hypothetical protein | elastic_net, lasso | 5.74477934694911e-55 | 13506 | — |
| SORBI_3004G197600 | 4 | 54869063–54874521 | hypothetical protein | elastic_net, lasso | 5.74477934694911e-55 | 1506 | — |
| SORBI_3004G197700 | 4 | 54876205–54878941 | hypothetical protein | elastic_net, lasso | 5.74477934694911e-55 | 0 | — |
| SORBI_3004G197800 | 4 | 54880488–54880811 | hypothetical protein | elastic_net, lasso | 5.74477934694911e-55 | 746 | — |
| SORBI_3004G197900 | 4 | 54884531–54886147 | hypothetical protein | elastic_net, lasso | 5.74477934694911e-55 | 2767 | — |
| SORBI_3004G198000 | 4 | 54900294–54904144 | Serine/threonine-protein kinase Nek6 [Source:Projected from Arabidopsis thaliana (AT3G20860) UniProtKB/Swiss-Prot;Acc:Q9LT35] | elastic_net, lasso | 5.74477934694911e-55 | 0 | — |
| SORBI_3004G198100 | 4 | 54911129–54914224 | hypothetical protein | elastic_net, lasso | 1.6701614896303e-19 | 4344 | — |
| SORBI_3004G198200 | 4 | 54920803–54923419 | hypothetical protein | elastic_net, lasso | 3.87588054086893e-19 | 14018 | — |
| SORBI_3004G198300 | 4 | 54924402–54934806 | hypothetical protein | elastic_net, lasso | 3.16961315522269e-18 | 17617 | — |
| SORBI_3006G001900 | 6 | 339710–349053 | hypothetical protein | xgboost | 1.6946555077331e-19 | 18447 | xgboost |
| SORBI_3006G002000 | 6 | 358650–365524 | hypothetical protein | xgboost | 1.6946555077331e-19 | 1976 | xgboost |
| SORBI_3006G002100 | 6 | 367407–370827 | hypothetical protein | xgboost | 1.6946555077331e-19 | 0 | xgboost |
| SORBI_3006G002201 | 6 | 371460–374127 | hypothetical protein | xgboost | 1.6946555077331e-19 | 3960 | xgboost |
| SORBI_3006G002300 | 6 | 378370–382824 | hypothetical protein | xgboost | 1.6946555077331e-19 | 10870 | xgboost |
| SORBI_3006G002400 | 6 | 383980–398526 | Fatty acid amide hydrolase [Source:Projected from Arabidopsis thaliana (AT5G64440) UniProtKB/Swiss-Prot;Acc:Q7XJJ7] | xgboost | 1.6946555077331e-19 | 16480 | xgboost |
| SORBI_3006G029000 | 6 | 6109792–6112839 | hypothetical protein | cnn, random_forest, rrblup | 3.00234082326994e-13 | 19896 | cnn, random_forest, rrblup |
| SORBI_3006G029100 | 6 | 6114906–6132100 | Actin-related protein 9 [Source:Projected from Arabidopsis thaliana (AT5G43500) UniProtKB/Swiss-Prot;Acc:Q9LSW2] | cnn, random_forest, rrblup | 3.00234082326994e-13 | 635 | cnn, random_forest, rrblup |
| SORBI_3006G029200 | 6 | 6132289–6135018 | Subtilisin-like protease SBT2.4 [Source:Projected from Arabidopsis thaliana (AT1G62340) UniProtKB/Swiss-Prot;Acc:F4HYR6] | cnn, random_forest, rrblup | 3.00234082326994e-13 | 0 | cnn, random_forest, rrblup |
| SORBI_3006G029250 | 6 | 6135492–6136383 | hypothetical protein | cnn, random_forest, rrblup | 3.00234082326994e-13 | 2757 | cnn, random_forest, rrblup |
| SORBI_3006G029300 | 6 | 6137548–6144031 | DNA repair protein RAD5B [Source:Projected from Arabidopsis thaliana (AT5G43530) UniProtKB/Swiss-Prot;Acc:Q9FIY7] | cnn, random_forest, rrblup | 3.00234082326994e-13 | 4813 | cnn, random_forest, rrblup |
| SORBI_3006G029400 | 6 | 6152077–6156376 | hypothetical protein | cnn, random_forest, rrblup | 3.00234082326994e-13 | 19342 | cnn, random_forest, rrblup |
| SORBI_3006G031200 | 6 | 6702195–6709033 | hypothetical protein | cnn, random_forest, rrblup | 2.43885493412517e-17 | 11569 | cnn, random_forest, rrblup |
| SORBI_3006G031300 | 6 | 6738643–6743790 | hypothetical protein | cnn, random_forest, rrblup | 2.43885493412517e-17 | 18041 | cnn, random_forest, rrblup |
| SORBI_3006G031400 | 6 | 6744040–6745770 | hypothetical protein | cnn, random_forest, rrblup | 2.43885493412517e-17 | 23438 | cnn, random_forest, rrblup |
| SORBI_3006G031833 | 6 | 6875918–6882150 | hypothetical protein | cnn, random_forest, rrblup | 2.6934245209222e-14 | 8422 | cnn, random_forest, rrblup |
| SORBI_3006G031866 | 6 | 6883186–6887249 | hypothetical protein | cnn, random_forest, rrblup | 2.6934245209222e-14 | 3323 | cnn, random_forest, rrblup |
| SORBI_3006G031900 | 6 | 6888717–6890214 | Expansin-A11 [Source:Projected from Arabidopsis thaliana (AT1G20190) UniProtKB/Swiss-Prot;Acc:Q9LNU3] | cnn, random_forest, rrblup | 2.6934245209222e-14 | 358 | cnn, random_forest, rrblup |
| SORBI_3006G032000 | 6 | 6890787–6892503 | hypothetical protein | cnn, random_forest, rrblup | 2.6934245209222e-14 | 215 | cnn, random_forest, rrblup |
| SORBI_3006G032033 | 6 | 6928317–6929279 | hypothetical protein | random_forest, rrblup | 3.8456117394811e-13 | 15433 | random_forest, rrblup |
| SORBI_3006G032066 | 6 | 6929918–6930805 | hypothetical protein | random_forest, rrblup | 3.8456117394811e-13 | 13907 | random_forest, rrblup |
| SORBI_3006G032100 | 6 | 6967374–6978381 | hypothetical protein | random_forest, rrblup | 3.8456117394811e-13 | 22662 | random_forest, rrblup |
| SORBI_3006G032500 | 6 | 7194830–7198368 | hypothetical protein | cnn, random_forest, rrblup | 4.11472882281762e-22 | 7026 | cnn, random_forest, rrblup |
| SORBI_3006G032600 | 6 | 7199352–7203769 | Receptor homology region, transmembrane domain- and RING domain-containing protein 1 [Source:Projected from Arabidopsis thaliana (AT5G66160) UniProtKB/Swiss-Prot;Acc:Q9M622] | cnn, random_forest, rrblup | 4.11472882281762e-22 | 1625 | cnn, random_forest, rrblup |
| SORBI_3006G032900 | 6 | 7483839–7493581 | hypothetical protein | cnn, random_forest, rrblup | 7.60810401604255e-14 | 7612 | cnn, random_forest, rrblup |
| SORBI_3006G033001 | 6 | 7505109–7508651 | hypothetical protein | cnn, random_forest, rrblup | 6.17282080795682e-15 | 3916 | cnn, random_forest, rrblup |
| SORBI_3006G033101 | 6 | 7734133–7780414 | Cleavage and polyadenylation specificity factor subunit 1 [Source:Projected from Arabidopsis thaliana (AT5G51660) UniProtKB/Swiss-Prot;Acc:Q9FGR0] | cnn, random_forest, rrblup | 1.47661975208587e-21 | 9146 | cnn, random_forest, rrblup |
| SORBI_3006G034000 | 6 | 8976562–8982383 | S-acyltransferase [Source:Projected from Arabidopsis thaliana (AT3G60800) UniProtKB/TrEMBL;Acc:A0A178VIL0] | cnn, random_forest | 5.33662723465306e-11 | 7112 | cnn, random_forest |
| SORBI_3006G034100 | 6 | 9076504–9089069 | hypothetical protein | cnn, random_forest, rrblup | 1.10378264183196e-16 | 4540 | cnn, random_forest, rrblup |
| SORBI_3006G034200 | 6 | 9222487–9226442 | hypothetical protein | cnn, random_forest, rrblup | 9.314732538539e-20 | 972 | cnn, random_forest, rrblup |
| SORBI_3006G034225 | 6 | 9278514–9280416 | hypothetical protein | cnn, random_forest, rrblup | 1.3322966922407e-18 | 16985 | cnn, random_forest, rrblup |
| SORBI_3006G034275 | 6 | 9449975–9450824 | hypothetical protein | random_forest, rrblup | 7.02897644390945e-18 | 6071 | random_forest, rrblup |
| SORBI_3006G034300 | 6 | 9689969–9694142 | hypothetical protein | random_forest, rrblup | 4.12397035002451e-16 | 14157 | random_forest, rrblup |
| SORBI_3006G034400 | 6 | 9696690–9705320 | hypothetical protein | random_forest, rrblup | 4.12397035002451e-16 | 2979 | random_forest, rrblup |
| SORBI_3006G034900 | 6 | 10292135–10297961 | hypothetical protein | random_forest, rrblup | 3.20662199643277e-17 | 0 | random_forest, rrblup |
| SORBI_3006G035200 | 6 | 10549136–10566431 | hypothetical protein | random_forest, rrblup | 8.66073934093041e-22 | 8628 | random_forest, rrblup |
| SORBI_3006G035400 | 6 | 10674128–10679307 | hypothetical protein | random_forest, rrblup | 3.26911050636628e-20 | 10231 | random_forest, rrblup |
| SORBI_3006G035500 | 6 | 10679473–10699003 | Prolyl 4-hydroxylase 1 [Source:Projected from Arabidopsis thaliana (AT2G43080) UniProtKB/Swiss-Prot;Acc:Q9ZW86] | cnn, random_forest, rrblup | 2.39386503284585e-23 | 4500 | cnn, random_forest, rrblup |
| SORBI_3006G035600 | 6 | 10924580–10932213 | hypothetical protein | cnn, random_forest, rrblup | 2.42716632340813e-20 | 5702 | cnn, random_forest, rrblup |
| SORBI_3006G035700 | 6 | 11019487–11021804 | hypothetical protein | cnn, random_forest, rrblup | 1.4315285998619e-23 | 11108 | cnn, random_forest, rrblup |
| SORBI_3006G036000 | 6 | 11388432–11388677 | hypothetical protein | cnn, random_forest, rrblup | 2.77382492527208e-21 | 24469 | cnn, random_forest, rrblup |
| SORBI_3006G036100 | 6 | 11444728–11461887 | Sister chromatid cohesion protein SCC4 [Source:Projected from Arabidopsis thaliana (AT5G51340) UniProtKB/Swiss-Prot;Acc:Q9FGN7] | cnn, random_forest, rrblup | 5.17044661096077e-24 | 5006 | cnn, random_forest, rrblup |
| SORBI_3006G036201 | 6 | 11682416–11683891 | hypothetical protein | random_forest, rrblup | 2.62429981017244e-15 | 12533 | random_forest, rrblup |
| SORBI_3006G036300 | 6 | 11836848–11837626 | hypothetical protein | random_forest, rrblup | 8.5857615561969e-13 | 2181 | random_forest, rrblup |
| SORBI_3006G037000 | 6 | 13613964–13615194 | hypothetical protein | cnn, random_forest, rrblup | 4.69068868874995e-20 | 15692 | cnn, random_forest, rrblup |
| SORBI_3006G037050 | 6 | 13898757–13902414 | hypothetical protein | cnn, random_forest, rrblup | 3.18769204725934e-25 | 2130 | cnn, random_forest, rrblup |
| SORBI_3006G037100 | 6 | 13902813–13904181 | hypothetical protein | cnn, random_forest, rrblup | 3.18769204725934e-25 | 6186 | cnn, random_forest, rrblup |
| SORBI_3006G037150 | 6 | 13915071–13915838 | hypothetical protein | cnn, random_forest, rrblup | 3.18769204725934e-25 | 6904 | cnn, random_forest, rrblup |
| SORBI_3006G037200 | 6 | 14022825–14026260 | hypothetical protein | cnn, random_forest, rrblup | 6.51630512127698e-26 | 7567 | cnn, random_forest, rrblup |
| SORBI_3006G037401 | 6 | 14153005–14164701 | hypothetical protein | cnn, random_forest, rrblup | 3.96565501938271e-16 | 0 | cnn, random_forest, rrblup |
| SORBI_3006G037600 | 6 | 14398069–14399299 | hypothetical protein | cnn, random_forest, rrblup | 3.67179352614628e-20 | 0 | cnn, random_forest, rrblup |
| SORBI_3006G037650 | 6 | 14403485–14404733 | hypothetical protein | cnn, random_forest, rrblup | 3.67179352614628e-20 | 4653 | cnn, random_forest, rrblup |
| SORBI_3006G037700 | 6 | 14487572–14548530 | hypothetical protein | cnn, random_forest, rrblup | 3.30097712664117e-23 | 0 | cnn, random_forest, rrblup |
| SORBI_3006G037900 | 6 | 14668159–14668958 | hypothetical protein | cnn, random_forest, rrblup | 1.04666934178602e-19 | 11208 | cnn, random_forest, rrblup |
| SORBI_3006G038000 | 6 | 15097342–15143434 | hypothetical protein | cnn, random_forest, rrblup | 7.3076477267947e-18 | 4092 | cnn, random_forest, rrblup |
| SORBI_3006G038100 | 6 | 15323240–15325856 | hypothetical protein | cnn, random_forest, rrblup | 5.90023476677048e-21 | 1527 | cnn, random_forest, rrblup |
| SORBI_3006G038200 | 6 | 15377438–15386416 | hypothetical protein | cnn, random_forest, rrblup | 1.09587804460485e-20 | 2941 | cnn, random_forest, rrblup |
| SORBI_3006G038300 | 6 | 15714671–15717556 | hypothetical protein | cnn, random_forest, rrblup | 3.63921415889764e-27 | 1495 | cnn, random_forest, rrblup |
| SORBI_3006G038350 | 6 | 15952686–15953984 | hypothetical protein | cnn, random_forest, rrblup | 1.82422430579857e-22 | 23499 | cnn, random_forest, rrblup |
| SORBI_3006G038400 | 6 | 15970957–15986533 | hypothetical protein | cnn, random_forest, rrblup | 1.15243999818172e-23 | 0 | cnn, random_forest, rrblup |
| SORBI_3006G038700 | 6 | 16272026–16274313 | hypothetical protein | cnn, random_forest, rrblup | 2.62187205730514e-25 | 6432 | cnn, random_forest, rrblup |
| SORBI_3006G038800 | 6 | 16393472–16405104 | hypothetical protein | cnn, random_forest, rrblup, svm | 8.70593458371829e-25 | 102 | cnn, random_forest, rrblup, svm |
| SORBI_3006G038850 | 6 | 16409667–16411194 | hypothetical protein | cnn, random_forest, rrblup, svm | 7.28567737609736e-26 | 861 | cnn, random_forest, rrblup, svm |
| SORBI_3006G039000 | 6 | 16632713–16633587 | hypothetical protein | cnn, random_forest, rrblup | 1.09329343707843e-20 | 23041 | cnn, random_forest, rrblup |
| SORBI_3006G039100 | 6 | 16726714–16727398 | hypothetical protein | cnn, random_forest, rrblup | 1.14297493542869e-25 | 7883 | cnn, random_forest, rrblup |
| SORBI_3006G039300 | 6 | 17373345–17376101 | hypothetical protein | cnn, random_forest, rrblup, svm | 1.5433804046043e-25 | 0 | cnn, random_forest, rrblup, svm |
| SORBI_3006G039400 | 6 | 17428237–17439392 | Metal tolerance protein C4 [Source:Projected from Arabidopsis thaliana (AT1G51610) UniProtKB/Swiss-Prot;Acc:Q8H1G3] | cnn, random_forest, rrblup | 2.18851531529552e-25 | 7052 | cnn, random_forest, rrblup |
| SORBI_3006G039500 | 6 | 17967739–17968344 | hypothetical protein | cnn, random_forest, rrblup | 1.91270355032465e-19 | 837 | cnn, random_forest, rrblup |
| SORBI_3006G039600 | 6 | 18909872–18910787 | hypothetical protein | cnn, random_forest, rrblup | 4.41341149807639e-28 | 5720 | cnn, random_forest, rrblup |
| SORBI_3006G039700 | 6 | 18911952–18912661 | hypothetical protein | cnn, random_forest, rrblup | 4.41341149807639e-28 | 3846 | cnn, random_forest, rrblup |
| SORBI_3006G039800 | 6 | 19123733–19165312 | hypothetical protein | cnn, random_forest, rrblup | 5.88551503007601e-27 | 0 | cnn, random_forest, rrblup |
| SORBI_3006G039900 | 6 | 19154036–19155151 | hypothetical protein | cnn, random_forest, rrblup | 5.88551503007601e-27 | 3439 | cnn, random_forest, rrblup |
| SORBI_3006G040000 | 6 | 19231953–19236362 | hypothetical protein | cnn, random_forest, rrblup | 6.92438684713773e-27 | 474 | cnn, random_forest, rrblup |
| SORBI_3006G040101 | 6 | 19310258–19314726 | hypothetical protein | cnn, random_forest, rrblup | 9.8774166031295e-27 | 6980 | cnn, random_forest, rrblup |
| SORBI_3006G040201 | 6 | 19847940–19849865 | hypothetical protein | cnn, random_forest, rrblup, svm | 4.47969287297343e-27 | 21846 | cnn, random_forest, rrblup, svm |
| SORBI_3006G040301 | 6 | 20621419–20623356 | hypothetical protein | cnn, random_forest, rrblup | 1.33505228456661e-29 | 15560 | cnn, random_forest, rrblup |
| SORBI_3006G040500 | 6 | 25522678–25574669 | hypothetical protein | cnn, random_forest, rrblup | 9.50078957080778e-24 | 0 | cnn, random_forest, rrblup |
| SORBI_3006G040550 | 6 | 25655856–25657706 | hypothetical protein | cnn, random_forest, rrblup | 8.79790013169395e-18 | 24145 | cnn, random_forest, rrblup |
| SORBI_3006G040600 | 6 | 25679860–25680403 | hypothetical protein | cnn, random_forest, rrblup | 1.20111117774366e-22 | 22460 | cnn, random_forest, rrblup |
| SORBI_3006G040700 | 6 | 25682536–25683370 | hypothetical protein | cnn, random_forest, rrblup | 1.20111117774366e-22 | 19493 | cnn, random_forest, rrblup |
| SORBI_3006G040800 | 6 | 25956238–25968520 | hypothetical protein | cnn, rrblup | 7.06351410932141e-12 | 317 | cnn, rrblup |
| SORBI_3006G040900 | 6 | 26341712–26342308 | hypothetical protein | cnn, random_forest, rrblup | 8.84171356042729e-28 | 5041 | cnn, random_forest, rrblup |
| SORBI_3006G041266 | 6 | 26634834–26637184 | hypothetical protein | cnn, random_forest, rrblup | 5.47321358560693e-25 | 10741 | cnn, random_forest, rrblup |
| SORBI_3006G041432 | 6 | 26637223–26640682 | hypothetical protein | cnn, random_forest, rrblup | 5.47321358560693e-25 | 7243 | cnn, random_forest, rrblup |
| SORBI_3006G041600 | 6 | 26695403–26707691 | hypothetical protein | cnn, random_forest, rrblup | 2.26893674613448e-23 | 3059 | cnn, random_forest, rrblup |
| SORBI_3006G041750 | 6 | 27624059–27626473 | hypothetical protein | cnn, random_forest, rrblup | 6.13981305021628e-30 | 32 | cnn, random_forest, rrblup |
| SORBI_3006G041800 | 6 | 27719587–27726424 | hypothetical protein | cnn, random_forest, rrblup | 2.80667534401101e-23 | 536 | cnn, random_forest, rrblup |
| SORBI_3006G041866 | 6 | 27720118–27720838 | hypothetical protein | cnn, random_forest, rrblup | 2.80667534401101e-23 | 6122 | cnn, random_forest, rrblup |
| SORBI_3006G041932 | 6 | 27983017–27984975 | hypothetical protein | cnn, random_forest, rrblup | 2.21877136734898e-26 | 24258 | cnn, random_forest, rrblup |
| SORBI_3006G042000 | 6 | 28025980–28027266 | hypothetical protein | cnn, random_forest, rrblup, svm | 1.68659054948321e-29 | 3916 | cnn, random_forest, rrblup, svm |
| SORBI_3006G042100 | 6 | 28066329–28067437 | hypothetical protein | cnn, random_forest, rrblup | 2.19791909788656e-27 | 18660 | cnn, random_forest, rrblup |
| SORBI_3006G042200 | 6 | 28152845–28164202 | hypothetical protein | cnn, random_forest, rrblup | 6.90195118673928e-19 | 3753 | cnn, random_forest, rrblup |
| SORBI_3006G042425 | 6 | 29507957–29511664 | hypothetical protein | cnn, random_forest, rrblup, svm | 2.22348127965934e-33 | 22279 | cnn, random_forest, rrblup, svm |
| SORBI_3006G042500 | 6 | 29537324–29539918 | hypothetical protein | cnn, random_forest, rrblup | 2.74428945798619e-17 | 23811 | cnn, random_forest, rrblup |
| SORBI_3006G042600 | 6 | 29554460–29554936 | hypothetical protein | cnn, random_forest, rrblup | 2.74428945798619e-17 | 8793 | cnn, random_forest, rrblup |
| SORBI_3006G042800 | 6 | 29564473–29565658 | hypothetical protein | cnn, random_forest, rrblup | 2.74428945798619e-17 | 744 | cnn, random_forest, rrblup |
| SORBI_3006G042900 | 6 | 29565542–29569247 | hypothetical protein | cnn, random_forest, rrblup | 2.74428945798619e-17 | 1813 | cnn, random_forest, rrblup |
| SORBI_3006G043101 | 6 | 29570514–29574360 | hypothetical protein | cnn, random_forest, rrblup | 2.74428945798619e-17 | 6785 | cnn, random_forest, rrblup |
| SORBI_3006G043300 | 6 | 29628156–29629364 | hypothetical protein | cnn, random_forest, rrblup, svm | 1.74083488716349e-35 | 24 | cnn, random_forest, rrblup, svm |
| SORBI_3006G043400 | 6 | 29628159–29629105 | hypothetical protein | cnn, random_forest, rrblup, svm | 1.74083488716349e-35 | 283 | cnn, random_forest, rrblup, svm |
| SORBI_3006G043600 | 6 | 30284140–30288244 | hypothetical protein | cnn, random_forest, rrblup | 3.6555502129837e-27 | 5287 | cnn, random_forest, rrblup |
| SORBI_3006G043700 | 6 | 30291159–30297989 | hypothetical protein | cnn, random_forest, rrblup | 3.6555502129837e-27 | 3087 | cnn, random_forest, rrblup |
| SORBI_3006G043750 | 6 | 30300276–30303043 | hypothetical protein | cnn, random_forest, rrblup, svm | 3.6555502129837e-27 | 0 | cnn, random_forest, rrblup, svm |
| SORBI_3006G043800 | 6 | 30398857–30401232 | hypothetical protein | cnn, random_forest, rrblup | 1.66443208496858e-16 | 1790 | cnn, random_forest, rrblup |
| SORBI_3006G043901 | 6 | 30422512–30423328 | hypothetical protein | cnn | 2.49967655917108e-16 | 12570 | cnn |
| SORBI_3006G044000 | 6 | 30653544–30655929 | hypothetical protein | cnn, random_forest, rrblup | 3.80262033972586e-20 | 16394 | cnn, random_forest, rrblup |
| SORBI_3006G044100 | 6 | 30770150–30772258 | hypothetical protein | cnn, random_forest, rrblup | 1.56195907810217e-15 | 16995 | cnn, random_forest, rrblup |
| SORBI_3006G044200 | 6 | 30800599–30803421 | hypothetical protein | cnn, random_forest, rrblup | 1.56195907810217e-15 | 5505 | cnn, random_forest, rrblup |
| SORBI_3006G044301 | 6 | 30811016–30816152 | hypothetical protein | cnn, random_forest, rrblup | 1.56195907810217e-15 | 15922 | cnn, random_forest, rrblup |
| SORBI_3006G044400 | 6 | 30971365–30982488 | hypothetical protein | cnn, random_forest, rrblup | 4.74576558548688e-21 | 0 | cnn, random_forest, rrblup |
| SORBI_3006G044466 | 6 | 31026444–31036937 | hypothetical protein | cnn, random_forest, rrblup | 1.78138844807033e-24 | 0 | cnn, random_forest, rrblup |
| SORBI_3006G044532 | 6 | 31084372–31086231 | hypothetical protein | cnn, random_forest, rrblup | 4.71987968403599e-20 | 5410 | cnn, random_forest, rrblup |
| SORBI_3006G044600 | 6 | 31236917–31244123 | Eukaryotic translation initiation factor 3 subunit H [Source:Projected from Arabidopsis thaliana (AT1G10840) UniProtKB/Swiss-Prot;Acc:Q9C5Z2] | cnn | 2.06758273010969e-11 | 7381 | cnn |
| SORBI_3006G044800 | 6 | 31450469–31451300 | hypothetical protein | random_forest | 4.49602328713139e-11 | 334 | random_forest |
| SORBI_3006G045601 | 6 | 32135064–32137688 | hypothetical protein | cnn, random_forest, rrblup | 1.18949938210635e-17 | 1250 | cnn, random_forest, rrblup |
| SORBI_3006G045700 | 6 | 32136411–32138414 | hypothetical protein | cnn, random_forest, rrblup | 1.18949938210635e-17 | 2597 | cnn, random_forest, rrblup |
| SORBI_3006G046100 | 6 | 32225391–32226244 | hypothetical protein | cnn, random_forest, rrblup, xgboost | 1.39976127935386e-27 | 2282 | cnn, random_forest, rrblup, xgboost |
| SORBI_3006G046200 | 6 | 32251260–32252013 | hypothetical protein | cnn, random_forest, rrblup, xgboost | 1.39976127935386e-27 | 623 | cnn, random_forest, rrblup, xgboost |
| SORBI_3006G046300 | 6 | 32263832–32274069 | hypothetical protein | cnn, random_forest, rrblup, xgboost | 1.39976127935386e-27 | 4999 | cnn, random_forest, rrblup, xgboost |
| SORBI_3006G046400 | 6 | 32278337–32280913 | hypothetical protein | random_forest, rrblup | 1.55071379867818e-13 | 0 | random_forest, rrblup |
| SORBI_3006G046500 | 6 | 32281051–32286539 | hypothetical protein | random_forest, rrblup | 1.55071379867818e-13 | 1983 | random_forest, rrblup |
| SORBI_3006G046600 | 6 | 32287957–32294195 | hypothetical protein | random_forest, rrblup | 1.55071379867818e-13 | 8889 | random_forest, rrblup |
| SORBI_3006G046700 | 6 | 32355055–32361010 | Vacuolar protein-sorting-associated protein 11 homolog [Source:Projected from Arabidopsis thaliana (AT2G05170) UniProtKB/Swiss-Prot;Acc:Q9SJ40] | cnn, random_forest, rrblup | 2.93652238258883e-24 | 3620 | cnn, random_forest, rrblup |
| SORBI_3006G046900 | 6 | 32372970–32374330 | hypothetical protein | cnn, random_forest, rrblup | 2.93652238258883e-24 | 0 | cnn, random_forest, rrblup |
| SORBI_3006G047000 | 6 | 32520971–32524834 | hypothetical protein | cnn, random_forest, rrblup | 5.39066222887694e-24 | 1519 | cnn, random_forest, rrblup |
| SORBI_3006G047100 | 6 | 32526787–32529908 | hypothetical protein | cnn, random_forest, rrblup | 5.39066222887694e-24 | 6067 | cnn, random_forest, rrblup |
| SORBI_3006G047200 | 6 | 32754421–32756223 | hypothetical protein | cnn, random_forest, rrblup, svm | 8.36911289703105e-33 | 0 | cnn, random_forest, rrblup, svm |
| SORBI_3006G047300 | 6 | 32775840–32781666 | hypothetical protein | cnn, random_forest, rrblup, svm | 8.36911289703105e-33 | 2724 | cnn, random_forest, rrblup, svm |
| SORBI_3006G047350 | 6 | 32796877–32798724 | hypothetical protein | cnn, random_forest, rrblup | 8.87892058777669e-22 | 17555 | cnn, random_forest, rrblup |
| SORBI_3006G047400 | 6 | 32813279–32815507 | hypothetical protein | cnn, random_forest, rrblup | 8.87892058777669e-22 | 772 | cnn, random_forest, rrblup |
| SORBI_3006G047500 | 6 | 32863629–32868565 | hypothetical protein | random_forest, rrblup | 3.58363679026393e-13 | 146 | random_forest, rrblup |
| SORBI_3006G047700 | 6 | 33548755–33551604 | hypothetical protein | cnn, random_forest, rrblup | 4.27166337139645e-27 | 0 | cnn, random_forest, rrblup |
| SORBI_3006G048000 | 6 | 33794879–33798931 | hypothetical protein | cnn, random_forest, rrblup | 7.35763840514916e-24 | 7543 | cnn, random_forest, rrblup |
| SORBI_3006G048100 | 6 | 33942055–33943303 | hypothetical protein | cnn, random_forest, rrblup | 5.38156256375096e-17 | 24496 | cnn, random_forest, rrblup |
| SORBI_3006G048700 | 6 | 34559165–34562646 | hypothetical protein | cnn, random_forest, rrblup | 1.50040319557511e-18 | 8087 | cnn, random_forest, rrblup |
| SORBI_3006G048925 | 6 | 35635177–35637075 | hypothetical protein | cnn, random_forest, rrblup | 3.49665671257426e-27 | 8789 | cnn, random_forest, rrblup |
| SORBI_3006G049000 | 6 | 35660502–35661343 | hypothetical protein | cnn, random_forest, rrblup | 3.49665671257426e-27 | 4102 | cnn, random_forest, rrblup |
| SORBI_3006G049100 | 6 | 35664153–35678118 | hypothetical protein | cnn, random_forest, rrblup | 3.49665671257426e-27 | 0 | cnn, random_forest, rrblup |
| SORBI_3006G049200 | 6 | 35678162–35684996 | hypothetical protein | cnn, random_forest, rrblup | 3.49665671257426e-27 | 12519 | cnn, random_forest, rrblup |
| SORBI_3006G049300 | 6 | 35685438–35689801 | hypothetical protein | cnn, random_forest, rrblup | 2.08658425460333e-24 | 19795 | cnn, random_forest, rrblup |
| SORBI_3006G049600 | 6 | 35879991–35916918 | hypothetical protein | cnn, random_forest, rrblup, svm | 2.82975834647486e-32 | 1386 | cnn, random_forest, rrblup, svm |
| SORBI_3006G049633 | 6 | 35903080–35904540 | hypothetical protein | cnn, random_forest, rrblup, svm | 2.82975834647486e-32 | 17393 | cnn, random_forest, rrblup, svm |
| SORBI_3006G049700 | 6 | 36626672–36630941 | hypothetical protein | cnn, random_forest, rrblup, svm | 1.6200779379361e-30 | 2884 | cnn, random_forest, rrblup, svm |
| SORBI_3006G049900 | 6 | 36790405–36795881 | hypothetical protein | rrblup | 5.3976277103381e-12 | 23998 | rrblup |
| SORBI_3006G050000 | 6 | 36803025–36807791 | hypothetical protein | random_forest, rrblup | 4.91045319535207e-18 | 12088 | random_forest, rrblup |
| SORBI_3006G050050 | 6 | 36893354–36896021 | hypothetical protein | cnn, random_forest, rrblup, svm | 1.66638580379306e-24 | 5493 | cnn, random_forest, rrblup, svm |
| SORBI_3006G050100 | 6 | 37265585–37268887 | hypothetical protein | random_forest, rrblup | 2.38131480812412e-12 | 9622 | random_forest, rrblup |
| SORBI_3006G063500 | 6 | 42256051–42259711 | hypothetical protein | elastic_net, lasso | 2.02687066917049e-21 | 1418 | — |
| SORBI_3006G063600 | 6 | 42273658–42277646 | Probable alpha-amylase 2 [Source:Projected from Arabidopsis thaliana (AT1G76130) UniProtKB/Swiss-Prot;Acc:Q8LFG1] | elastic_net, lasso | 2.02687066917049e-21 | 19025 | — |
| SORBI_3007G150700 | 7 | 58262877–58270529 | hypothetical protein | elastic_net, lasso | 4.44318757991e-18 | 2241 | — |
| SORBI_3007G150800 | 7 | 58272688–58276066 | hypothetical protein | elastic_net, lasso | 4.44318757991e-18 | 0 | — |
| SORBI_3007G150900 | 7 | 58283043–58284215 | hypothetical protein | elastic_net, lasso | 4.44318757991e-18 | 9310 | — |
| SORBI_3007G151100 | 7 | 58295202–58299643 | 12-oxophytodienoate reductase (EC:1.3.1.42), Jasmonic acid (JA) biosynthesi [Source: Projected from Oryza sativa (Os08g0459600)] | elastic_net, lasso | 4.44318757991e-18 | 21469 | — |
| SORBI_3008G034600 | 8 | 3193539–3207822 | hypothetical protein | elastic_net, lasso | 4.40343253277375e-75 | 8983 | — |
| SORBI_3008G034700 | 8 | 3217335–3218607 | hypothetical protein | elastic_net, lasso | 4.40343253277375e-75 | 530 | — |
| SORBI_3008G034800 | 8 | 3225062–3225730 | hypothetical protein | elastic_net, lasso | 4.40343253277375e-75 | 4716 | — |
| SORBI_3008G034900 | 8 | 3230392–3231957 | hypothetical protein | elastic_net, lasso | 4.40343253277375e-75 | 10046 | — |
| SORBI_3008G035000 | 8 | 3233071–3234240 | hypothetical protein | elastic_net, lasso | 4.40343253277375e-75 | 12725 | — |
| SORBI_3009G204900 | 9 | 55341679–55346555 | hypothetical protein | elastic_net, lasso | 3.08824834996475e-15 | 23268 | — |
| SORBI_3009G205000 | 9 | 55349076–55354391 | hypothetical protein | elastic_net, lasso | 3.08824834996475e-15 | 15432 | — |
| SORBI_3009G205100 | 9 | 55355363–55357077 | hypothetical protein | elastic_net, lasso | 3.08824834996475e-15 | 12746 | — |
| SORBI_3009G205200 | 9 | 55360166–55365542 | hypothetical protein | elastic_net, lasso | 3.60604054648592e-19 | 4281 | — |
| SORBI_3009G205300 | 9 | 55366410–55368729 | hypothetical protein | elastic_net, lasso | 3.60604054648592e-19 | 1094 | — |
| SORBI_3009G205400 | 9 | 55373696–55376417 | hypothetical protein | elastic_net, lasso | 8.28049062681973e-27 | 3873 | — |
| SORBI_3009G205500 | 9 | 55378027–55379058 | hypothetical protein | elastic_net, lasso | 9.3340694536328e-30 | 5948 | — |
| SORBI_3009G205600 | 9 | 55382641–55384578 | hypothetical protein | elastic_net, lasso | 9.3340694536328e-30 | 428 | — |
| SORBI_3009G205700 | 9 | 55384638–55387757 | hypothetical protein | elastic_net, lasso | 9.3340694536328e-30 | 0 | — |
| SORBI_3009G205800 | 9 | 55392258–55393928 | hypothetical protein | elastic_net, lasso | 9.90394693688398e-41 | 6225 | — |
| SORBI_3009G205900 | 9 | 55399431–55401971 | hypothetical protein | elastic_net, lasso | 9.90394693688398e-41 | 0 | — |
| SORBI_3009G206000 | 9 | 55406829–55408789 | hypothetical protein | elastic_net, lasso | 9.90394693688398e-41 | 294 | — |
| SORBI_3009G206100 | 9 | 55414343–55417669 | hypothetical protein | elastic_net, lasso | 9.90394693688398e-41 | 843 | — |
| SORBI_3009G206150 | 9 | 55417698–55424021 | hypothetical protein | elastic_net, lasso | 9.90394693688398e-41 | 4198 | — |
| SORBI_3009G206200 | 9 | 55424218–55425317 | hypothetical protein | elastic_net, lasso | 9.90394693688398e-41 | 4987 | — |
| SORBI_3009G206250 | 9 | 55427222–55428711 | hypothetical protein | elastic_net, lasso | 9.90394693688398e-41 | 1593 | — |
| SORBI_3009G206300 | 9 | 55430105–55431561 | hypothetical protein | elastic_net, lasso | 9.90394693688398e-41 | 0 | — |
| SORBI_3009G206400 | 9 | 55435072–55436757 | hypothetical protein | elastic_net, lasso | 9.90394693688398e-41 | 4768 | — |
| SORBI_3009G206500 | 9 | 55438002–55447812 | hypothetical protein | elastic_net, lasso | 9.90394693688398e-41 | 1339 | — |
| SORBI_3009G206600 | 9 | 55454068–55454852 | hypothetical protein | elastic_net, lasso | 5.88674111021348e-23 | 1678 | — |
| SORBI_3009G206700 | 9 | 55457675–55462121 | hypothetical protein | elastic_net, lasso | 4.7590789219572e-12 | 2691 | — |
| SORBI_3009G206800 | 9 | 55463596–55464452 | hypothetical protein | elastic_net, lasso | 4.7590789219572e-12 | 360 | — |
| SORBI_3009G206900 | 9 | 55466269–55468587 | hypothetical protein | elastic_net, lasso | 4.7590789219572e-12 | 1457 | — |
| SORBI_3009G207000 | 9 | 55471984–55475756 | hypothetical protein | elastic_net, lasso | 4.7590789219572e-12 | 7172 | — |
| SORBI_3009G207100 | 9 | 55476508–55480539 | hypothetical protein | elastic_net, lasso | 4.7590789219572e-12 | 11696 | — |
| SORBI_3009G207200 | 9 | 55481844–55485053 | ER lumen protein-retaining receptor A [Source:Projected from Arabidopsis thaliana (AT1G29330) UniProtKB/Swiss-Prot;Acc:P35402] | elastic_net, lasso | 4.7590789219572e-12 | 17032 | — |
| SORBI_3009G207300 | 9 | 55485372–55488062 | hypothetical protein | elastic_net, lasso | 4.7590789219572e-12 | 20560 | — |
| SORBI_3009G208400 | 9 | 55573670–55574267 | hypothetical protein | elastic_net | 2.47800963454811e-13 | 16520 | — |
| SORBI_3009G208500 | 9 | 55574821–55575312 | hypothetical protein | elastic_net | 2.47800963454811e-13 | 15475 | — |
| SORBI_3009G208600 | 9 | 55579384–55580745 | hypothetical protein | elastic_net | 2.47800963454811e-13 | 10042 | — |
| SORBI_3009G208700 | 9 | 55583465–55584955 | hypothetical protein | elastic_net | 2.47800963454811e-13 | 5832 | — |
| SORBI_3009G208800 | 9 | 55588240–55592680 | hypothetical protein | elastic_net | 2.47800963454811e-13 | 0 | — |
| SORBI_3009G208900 | 9 | 55595373–55598438 | hypothetical protein | elastic_net | 2.47800963454811e-13 | 4586 | — |
| SORBI_3009G209001 | 9 | 55599492–55600489 | hypothetical protein | elastic_net | 2.47800963454811e-13 | 8705 | — |
| SORBI_3009G209100 | 9 | 55602292–55605545 | hypothetical protein | elastic_net | 2.47800963454811e-13 | 11505 | — |
| SORBI_3009G209150 | 9 | 55605626–55607174 | hypothetical protein | elastic_net | 2.47800963454811e-13 | 14839 | — |
| SORBI_3009G209200 | 9 | 55608786–55611009 | hypothetical protein | elastic_net | 2.47800963454811e-13 | 17999 | — |
| SORBI_3009G209300 | 9 | 55613968–55622092 | Probable starch synthase 4, chloroplastic/amyloplastic [Source:Projected from Arabidopsis thaliana (AT4G18240) UniProtKB/Swiss-Prot;Acc:Q0WVX5] | elastic_net | 2.47800963454811e-13 | 23181 | — |
| SORBI_3009G229800 | 9 | 57038653–57041166 | hypothetical protein | lasso | 1.71604533905864e-11 | 22346 | — |
| SORBI_3009G229900 | 9 | 57042535–57045813 | hypothetical protein | lasso | 1.71604533905864e-11 | 17699 | — |
| SORBI_3009G230000 | 9 | 57045814–57047188 | hypothetical protein | lasso | 1.71604533905864e-11 | 16324 | — |
| SORBI_3009G230100 | 9 | 57047847–57050999 | hypothetical protein | lasso | 1.71604533905864e-11 | 12513 | — |
| SORBI_3009G230200 | 9 | 57053831–57056771 | hypothetical protein | lasso | 1.71604533905864e-11 | 6741 | — |
| SORBI_3009G230300 | 9 | 57057294–57057964 | hypothetical protein | lasso | 1.71604533905864e-11 | 5548 | — |
| SORBI_3009G230400 | 9 | 57058073–57060459 | hypothetical protein | lasso | 1.71604533905864e-11 | 3053 | — |
| SORBI_3009G230500 | 9 | 57061616–57065103 | hypothetical protein | lasso | 1.71604533905864e-11 | 0 | — |
| SORBI_3009G230600 | 9 | 57064670–57072095 | hypothetical protein | lasso | 1.71604533905864e-11 | 1158 | — |
| SORBI_3009G230700 | 9 | 57072774–57076364 | hypothetical protein | lasso | 1.71604533905864e-11 | 9262 | — |
| SORBI_3009G230800 | 9 | 57093313–57095643 | hypothetical protein | elastic_net, lasso, xgboost | 2.24593370589274e-24 | 18761 | xgboost |
| SORBI_3009G230900 | 9 | 57105289–57106068 | hypothetical protein | elastic_net, lasso, xgboost | 2.24593370589274e-24 | 8336 | xgboost |
| SORBI_3009G231000 | 9 | 57109814–57110391 | hypothetical protein | elastic_net, lasso, xgboost | 2.24593370589274e-24 | 4013 | xgboost |
| SORBI_3009G231100 | 9 | 57113831–57116129 | Nucleotide-diphospho-sugar transferases superfamily protein [Source:Projected from Arabidopsis thaliana (AT1G53000) TAIR;Acc:AT1G53000] | elastic_net, lasso, xgboost | 2.24593370589274e-24 | 0 | xgboost |
| SORBI_3009G231200 | 9 | 57119705–57123264 | hypothetical protein | elastic_net, lasso, xgboost | 2.24593370589274e-24 | 0 | xgboost |
| SORBI_3009G231300 | 9 | 57124273–57127420 | hypothetical protein | elastic_net, lasso, xgboost | 2.24593370589274e-24 | 4050 | xgboost |
| SORBI_3009G231400 | 9 | 57129196–57131719 | hypothetical protein | elastic_net, lasso, xgboost | 2.24593370589274e-24 | 1189 | xgboost |
| SORBI_3009G231500 | 9 | 57138398–57140235 | hypothetical protein | elastic_net, lasso, xgboost | 2.24593370589274e-24 | 5490 | xgboost |
| SORBI_3009G231600 | 9 | 57151987–57154230 | hypothetical protein | elastic_net, lasso | 1.25500603826206e-23 | 19079 | — |
| SORBI_3009G231700 | 9 | 57154263–57161564 | hypothetical protein | elastic_net, lasso | 1.25500603826206e-23 | 21355 | — |
| SORBI_3009G235700 | 9 | 57463125–57468608 | hypothetical protein | elastic_net, lasso | 2.2382533884015e-16 | 24317 | — |
| SORBI_3009G235801 | 9 | 57469312–57470337 | hypothetical protein | elastic_net, lasso | 2.2382533884015e-16 | 22588 | — |
| SORBI_3009G235900 | 9 | 57473771–57478289 | hypothetical protein | elastic_net, lasso | 2.2382533884015e-16 | 14636 | — |
| SORBI_3009G236000 | 9 | 57477811–57480989 | hypothetical protein | elastic_net, lasso | 2.2382533884015e-16 | 11936 | — |
| SORBI_3009G236100 | 9 | 57487095–57489650 | hypothetical protein | elastic_net, lasso | 2.2382533884015e-16 | 3275 | — |
| SORBI_3009G236150 | 9 | 57491010–57493095 | hypothetical protein | elastic_net, lasso | 2.2382533884015e-16 | 0 | — |
| SORBI_3009G236200 | 9 | 57502067–57504402 | hypothetical protein | elastic_net, lasso | 2.2382533884015e-16 | 7320 | — |
| SORBI_3009G236300 | 9 | 57507657–57511287 | hypothetical protein | elastic_net, lasso | 2.2382533884015e-16 | 12910 | — |
| SORBI_3009G236400 | 9 | 57513307–57515626 | hypothetical protein | elastic_net, lasso | 2.2382533884015e-16 | 18560 | — |
| SORBI_3009G236500 | 9 | 57516030–57517708 | hypothetical protein | elastic_net, lasso | 2.2382533884015e-16 | 21283 | — |
| SORBI_3009G241300 | 9 | 57831731–57833246 | hypothetical protein | random_forest, rrblup | 5.9771061342381e-12 | 21277 | random_forest, rrblup |
| SORBI_3009G241400 | 9 | 57833247–57834977 | hypothetical protein | random_forest, rrblup | 5.9771061342381e-12 | 19546 | random_forest, rrblup |
| SORBI_3009G241500 | 9 | 57840234–57841783 | hypothetical protein | random_forest, rrblup | 5.9771061342381e-12 | 12740 | random_forest, rrblup |
| SORBI_3009G241600 | 9 | 57846240–57848402 | hypothetical protein | random_forest, rrblup | 5.9771061342381e-12 | 6121 | random_forest, rrblup |
| SORBI_3009G241700 | 9 | 57849592–57852737 | hypothetical protein | random_forest, rrblup | 5.9771061342381e-12 | 1786 | random_forest, rrblup |
| SORBI_3009G241801 | 9 | 57857672–57859371 | hypothetical protein | random_forest, rrblup | 5.9771061342381e-12 | 3149 | random_forest, rrblup |
| SORBI_3009G241900 | 9 | 57863194–57864332 | hypothetical protein | random_forest, rrblup | 5.9771061342381e-12 | 8671 | random_forest, rrblup |
| SORBI_3009G241966 | 9 | 57865116–57866312 | hypothetical protein | random_forest, rrblup | 5.9771061342381e-12 | 10593 | random_forest, rrblup |
| SORBI_3009G242032 | 9 | 57865966–57867271 | hypothetical protein | random_forest, rrblup | 5.9771061342381e-12 | 11443 | random_forest, rrblup |
| SORBI_3009G242100 | 9 | 57869640–57875363 | Hydroxyproline-rich glycoprotein family protein [Source:Projected from Arabidopsis thaliana (AT3G25690) UniProtKB/TrEMBL;Acc:A0A1I9LT48] | random_forest, rrblup | 5.9771061342381e-12 | 15117 | random_forest, rrblup |
| SORBI_3009G242200 | 9 | 57877842–57883218 | hypothetical protein | random_forest, rrblup | 5.9771061342381e-12 | 23319 | random_forest, rrblup |
| SORBI_3009G246700 | 9 | 58231144–58236699 | hypothetical protein | elastic_net, lasso, random_forest, rrblup, svm | 4.44718053122197e-14 | 23289 | random_forest, rrblup, svm |
| SORBI_3009G246800 | 9 | 58239184–58243871 | Receptor like protein kinase S.2 [Source:Projected from Arabidopsis thaliana (AT2G32800) UniProtKB/Swiss-Prot;Acc:O48837] | elastic_net, lasso, random_forest, rrblup, svm | 4.44718053122197e-14 | 16117 | random_forest, rrblup, svm |
| SORBI_3009G246950 | 9 | 58247025–58251886 | hypothetical protein | elastic_net, lasso, random_forest, rrblup, svm | 4.44718053122197e-14 | 8102 | random_forest, rrblup, svm |
| SORBI_3009G247100 | 9 | 58252379–58255448 | hypothetical protein | elastic_net, lasso, random_forest, rrblup, svm | 4.44718053122197e-14 | 4540 | random_forest, rrblup, svm |
| SORBI_3009G247200 | 9 | 58258253–58260963 | hypothetical protein | elastic_net, lasso, random_forest, rrblup, svm | 4.44718053122197e-14 | 0 | random_forest, rrblup, svm |
| SORBI_3009G247300 | 9 | 58261832–58265060 | hypothetical protein | elastic_net, lasso, random_forest, rrblup, svm | 4.44718053122197e-14 | 1844 | random_forest, rrblup, svm |
| SORBI_3009G247400 | 9 | 58278978–58286549 | hypothetical protein | elastic_net, lasso, random_forest, rrblup, svm | 4.44718053122197e-14 | 18990 | random_forest, rrblup, svm |
| SORBI_3009G251400 | 9 | 58637983–58645722 | hypothetical protein | elastic_net, lasso | 1.30102997662007e-20 | 15222 | — |
| SORBI_3009G251500 | 9 | 58648461–58659644 | Structural maintenance of chromosomes protein 3 [Source:Projected from Arabidopsis thaliana (AT2G27170) UniProtKB/Swiss-Prot;Acc:Q56YN8] | elastic_net, lasso | 1.30102997662007e-20 | 1300 | — |
| SORBI_3009G251600 | 9 | 58660882–58663426 | Cytochrome c oxidase, subunit Vb family protein [Source: Projected from Oryza sativa (Os01g0612200)] | elastic_net, lasso | 1.30102997662007e-20 | 0 | — |
| SORBI_3009G251700 | 9 | 58663676–58666616 | hypothetical protein | elastic_net, lasso | 1.30102997662007e-20 | 0 | — |
| SORBI_3009G251800 | 9 | 58668666–58673689 | hypothetical protein | elastic_net, lasso | 1.30102997662007e-20 | 2340 | — |
| SORBI_3009G252000 | 9 | 58676498–58678201 | Sugar transporter, Galactose transpor [Source: Projected from Oryza sativa (Os05g0588500)] | elastic_net, lasso | 1.30102997662007e-20 | 10172 | — |
| SORBI_3009G252100 | 9 | 58682087–58684835 | hypothetical protein | elastic_net, lasso | 1.30102997662007e-20 | 15761 | — |
| SORBI_3009G252200 | 9 | 58687003–58692445 | hypothetical protein | elastic_net, lasso | 1.55033457226793e-16 | 20677 | — |
## LIN — 191 gene rows

| Gene ID | Chr | Gene interval | GFF3 annotation | Supporting models | Minimum raw p | Nearest hit distance (bp) | Models with both components variable |
|---|---|---|---|---|---|---|---|
| SORBI_3001G311000 | 1 | 59789307–59792062 | hypothetical protein | elastic_net, lasso | 6.16111286579288e-18 | 171 | — |
| SORBI_3001G311050 | 1 | 59804646–59808195 | hypothetical protein | elastic_net, lasso | 1.29228811451098e-20 | 2670 | — |
| SORBI_3001G311100 | 1 | 59815900–59820935 | hypothetical protein | elastic_net, lasso | 1.29228811451098e-20 | 1820 | — |
| SORBI_3001G311200 | 1 | 59823673–59824484 | hypothetical protein | elastic_net, lasso | 1.56038462497572e-61 | 22 | — |
| SORBI_3001G311400 | 1 | 59829140–59830422 | hypothetical protein | elastic_net, lasso | 1.56038462497572e-61 | 1094 | — |
| SORBI_3001G311500 | 1 | 59832945–59841133 | hypothetical protein | elastic_net, lasso | 1.56038462497572e-61 | 1429 | — |
| SORBI_3001G311601 | 1 | 59842901–59843842 | hypothetical protein | elastic_net, lasso | 1.56038462497572e-61 | 3265 | — |
| SORBI_3001G311700 | 1 | 59854924–59856538 | hypothetical protein | elastic_net, lasso | 1.56038462497572e-61 | 0 | — |
| SORBI_3001G311800 | 1 | 59857179–59858182 | Protein EXORDIUM-like 5 [Source:Projected from Arabidopsis thaliana (AT2G17230) UniProtKB/Swiss-Prot;Acc:Q9SII5] | elastic_net, lasso | 1.56038462497572e-61 | 1017 | — |
| SORBI_3001G311833 | 1 | 59861736–59863679 | hypothetical protein | elastic_net, lasso | 1.56038462497572e-61 | 5574 | — |
| SORBI_3001G311866 | 1 | 59866325–59869067 | hypothetical protein | elastic_net, lasso | 1.56038462497572e-61 | 4296 | — |
| SORBI_3001G311900 | 1 | 59876279–59879288 | hypothetical protein | elastic_net, lasso | 9.84850390174277e-38 | 0 | — |
| SORBI_3001G312000 | 1 | 59881970–59882463 | hypothetical protein | elastic_net, lasso | 8.55349247907029e-24 | 983 | — |
| SORBI_3001G312100 | 1 | 59886130–59886629 | hypothetical protein | elastic_net, lasso | 8.55349247907029e-24 | 2383 | — |
| SORBI_3001G312200 | 1 | 59888793–59889404 | hypothetical protein | elastic_net, lasso | 8.55349247907029e-24 | 992 | — |
| SORBI_3001G312300 | 1 | 59892663–59893187 | hypothetical protein | elastic_net, lasso | 8.55349247907029e-24 | 2267 | — |
| SORBI_3001G312350 | 1 | 59897629–59898090 | hypothetical protein | elastic_net, lasso | 8.55349247907029e-24 | 39 | — |
| SORBI_3001G312400 | 1 | 59903218–59910559 | hypothetical protein | elastic_net, lasso | 8.55349247907029e-24 | 5089 | — |
| SORBI_3001G312500 | 1 | 59934525–59937882 | hypothetical protein | elastic_net, lasso | 1.00236938790187e-17 | 0 | — |
| SORBI_3001G312600 | 1 | 59965707–59970759 | Unspecified | elastic_net, lasso | 1.77140290649038e-16 | 0 | — |
| SORBI_3001G312700 | 1 | 59976130–59981158 | Putative pentatricopeptide repeat-containing protein At3g25060, mitochondrial [Source:Projected from Arabidopsis thaliana (AT3G25060) UniProtKB/Swiss-Prot;Acc:Q9LJR6] | elastic_net, lasso | 1.13465653163241e-12 | 7581 | — |
| SORBI_3001G312801 | 1 | 59984009–59985729 | hypothetical protein | elastic_net, lasso | 1.13465653163241e-12 | 15460 | — |
| SORBI_3001G312900 | 1 | 59989927–59995061 | hypothetical protein | elastic_net, lasso | 1.13465653163241e-12 | 21378 | — |
| SORBI_3002G012700 | 2 | 1159090–1163402 | hypothetical protein | elastic_net, lasso | 6.39020194293059e-12 | 23893 | — |
| SORBI_3002G012800 | 2 | 1168435–1170031 | hypothetical protein | elastic_net, lasso | 6.39020194293059e-12 | 17264 | — |
| SORBI_3002G012900 | 2 | 1172992–1173459 | hypothetical protein | elastic_net, lasso | 6.39020194293059e-12 | 13836 | — |
| SORBI_3002G013000 | 2 | 1173872–1174645 | hypothetical protein | elastic_net, lasso | 6.39020194293059e-12 | 12650 | — |
| SORBI_3002G013200 | 2 | 1181212–1185472 | hypothetical protein | elastic_net, lasso | 1.65762634832075e-39 | 1823 | — |
| SORBI_3002G013300 | 2 | 1199911–1201714 | hypothetical protein | elastic_net, lasso | 1.65762634832075e-39 | 0 | — |
| SORBI_3002G013400 | 2 | 1203254–1206649 | hypothetical protein | elastic_net, lasso | 1.65762634832075e-39 | 1709 | — |
| SORBI_3002G013500 | 2 | 1209868–1211685 | hypothetical protein | elastic_net, lasso | 1.65762634832075e-39 | 8323 | — |
| SORBI_3002G013550 | 2 | 1213772–1215161 | hypothetical protein | elastic_net, lasso | 1.65762634832075e-39 | 9528 | — |
| SORBI_3002G013600 | 2 | 1218373–1219884 | hypothetical protein | elastic_net, lasso | 1.65762634832075e-39 | 4805 | — |
| SORBI_3002G013700 | 2 | 1220641–1223299 | Pentatricopeptide repeat-containing protein At3g06430, chloroplastic [Source:Projected from Arabidopsis thaliana (AT3G06430) UniProtKB/Swiss-Prot;Acc:Q9SQU6] | elastic_net, lasso | 1.65762634832075e-39 | 1390 | — |
| SORBI_3002G013800 | 2 | 1225220–1234252 | hypothetical protein | elastic_net, lasso | 5.08728871163132e-19 | 531 | — |
| SORBI_3002G013850 | 2 | 1234765–1235554 | hypothetical protein | elastic_net, lasso | 5.08728871163132e-19 | 0 | — |
| SORBI_3002G013900 | 2 | 1236071–1251695 | hypothetical protein | elastic_net, lasso | 5.08728871163132e-19 | 1210 | — |
| SORBI_3002G013966 | 2 | 1251738–1252455 | hypothetical protein | elastic_net, lasso | 5.08728871163132e-19 | 16877 | — |
| SORBI_3002G014032 | 2 | 1255116–1256710 | hypothetical protein | elastic_net, lasso | 5.08728871163132e-19 | 20255 | — |
| SORBI_3002G014100 | 2 | 1258682–1260581 | hypothetical protein | elastic_net, lasso | 5.08728871163132e-19 | 23821 | — |
| SORBI_3002G337700 | 2 | 70491526–70498002 | hypothetical protein | svm | 2.82309790165223e-11 | 16592 | svm |
| SORBI_3002G337800 | 2 | 70511999–70514411 | hypothetical protein | svm | 2.82309790165223e-11 | 183 | svm |
| SORBI_3002G338000 | 2 | 70530638–70532022 | hypothetical protein | svm | 2.82309790165223e-11 | 16044 | svm |
| SORBI_3002G338100 | 2 | 70532745–70537338 | hypothetical protein | svm | 2.82309790165223e-11 | 18151 | svm |
| SORBI_3004G160200 | 4 | 50730850–50735134 | hypothetical protein | elastic_net, lasso | 5.05835331792406e-12 | 1838 | — |
| SORBI_3004G160300 | 4 | 50735703–50738537 | hypothetical protein | elastic_net, lasso | 5.05835331792406e-12 | 0 | — |
| SORBI_3004G160350 | 4 | 50757082–50759456 | hypothetical protein | elastic_net, lasso | 6.41763424989655e-18 | 1972 | — |
| SORBI_3004G160400 | 4 | 50759856–50764585 | hypothetical protein | elastic_net, lasso | 6.41763424989655e-18 | 4746 | — |
| SORBI_3004G160500 | 4 | 50769266–50770262 | hypothetical protein | elastic_net, lasso | 6.41763424989655e-18 | 0 | — |
| SORBI_3004G160600 | 4 | 50777632–50778311 | hypothetical protein | elastic_net, lasso | 1.04058837087199e-29 | 1119 | — |
| SORBI_3004G160700 | 4 | 50795838–50803317 | hypothetical protein | elastic_net, lasso | 1.04058837087199e-29 | 0 | — |
| SORBI_3004G160750 | 4 | 50801644–50803289 | hypothetical protein | elastic_net, lasso | 1.04058837087199e-29 | 0 | — |
| SORBI_3004G274200 | 4 | 61779005–61786882 | hypothetical protein | elastic_net, lasso | 3.33208205763613e-19 | 17605 | — |
| SORBI_3004G274300 | 4 | 61784962–61786177 | hypothetical protein | elastic_net, lasso | 3.33208205763613e-19 | 18310 | — |
| SORBI_3004G274400 | 4 | 61791760–61796307 | hypothetical protein | elastic_net, lasso | 3.33208205763613e-19 | 8180 | — |
| SORBI_3004G274500 | 4 | 61797921–61799697 | hypothetical protein | elastic_net, lasso | 3.33208205763613e-19 | 4790 | — |
| SORBI_3004G274600 | 4 | 61806550–61813471 | hypothetical protein | elastic_net, lasso | 3.33208205763613e-19 | 2063 | — |
| SORBI_3004G274700 | 4 | 61817845–61820755 | hypothetical protein | elastic_net, lasso | 3.33208205763613e-19 | 13358 | — |
| SORBI_3004G274800 | 4 | 61822795–61826114 | hypothetical protein | elastic_net, lasso | 3.33208205763613e-19 | 18308 | — |
| SORBI_3005G031700 | 5 | 2825369–2828892 | hypothetical protein | xgboost | 1.10459469500854e-13 | 6337 | xgboost |
| SORBI_3005G031800 | 5 | 2857790–2858363 | hypothetical protein | xgboost | 1.10459469500854e-13 | 13047 | xgboost |
| SORBI_3005G031901 | 5 | 2868889–2870741 | hypothetical protein | xgboost | 2.15024241118398e-12 | 24146 | xgboost |
| SORBI_3005G229500 | 5 | 71657939–71661103 | hypothetical protein | elastic_net, lasso | 7.17479289470307e-27 | 17799 | — |
| SORBI_3005G229600 | 5 | 71661965–71666149 | hypothetical protein | elastic_net, lasso | 7.17479289470307e-27 | 12753 | — |
| SORBI_3005G229700 | 5 | 71667519–71669800 | hypothetical protein | elastic_net, lasso | 7.17479289470307e-27 | 9102 | — |
| SORBI_3005G229800 | 5 | 71671311–71676047 | hypothetical protein | elastic_net, lasso | 7.17479289470307e-27 | 2855 | — |
| SORBI_3005G229900 | 5 | 71677259–71679283 | hypothetical protein | elastic_net, lasso | 7.17479289470307e-27 | 0 | — |
| SORBI_3005G230000 | 5 | 71680491–71683411 | hypothetical protein | elastic_net, lasso | 7.17479289470307e-27 | 0 | — |
| SORBI_3005G230100 | 5 | 71684680–71686761 | hypothetical protein | elastic_net, lasso | 7.17479289470307e-27 | 2300 | — |
| SORBI_3005G230200 | 5 | 71687476–71690143 | hypothetical protein | elastic_net, lasso | 7.17479289470307e-27 | 5096 | — |
| SORBI_3005G230300 | 5 | 71695455–71697374 | hypothetical protein | elastic_net, lasso | 7.17479289470307e-27 | 13075 | — |
| SORBI_3005G230400 | 5 | 71702180–71703840 | hypothetical protein | elastic_net, lasso | 7.17479289470307e-27 | 19800 | — |
| SORBI_3005G230500 | 5 | 71704861–71706712 | hypothetical protein | elastic_net, lasso | 7.17479289470307e-27 | 22481 | — |
| SORBI_3005G230600 | 5 | 71707275–71711592 | hypothetical protein | elastic_net, lasso | 4.50964612466825e-15 | 24895 | — |
| SORBI_3006G190400 | 6 | 54458421–54463486 | hypothetical protein | elastic_net, lasso | 3.11912358293956e-11 | 24873 | — |
| SORBI_3006G190500 | 6 | 54504529–54504726 | hypothetical protein | elastic_net, lasso | 1.37214340782634e-55 | 4725 | — |
| SORBI_3006G190600 | 6 | 54506332–54507995 | hypothetical protein | elastic_net, lasso | 1.37214340782634e-55 | 1456 | — |
| SORBI_3006G190700 | 6 | 54508748–54509546 | hypothetical protein | elastic_net, lasso | 1.37214340782634e-55 | 0 | — |
| SORBI_3006G190800 | 6 | 54515866–54518451 | bZIP transcription factor, Abscisic acid (ABA)-regulated transcriptio [Source: Projected from Oryza sativa (Os08g0472000)] | elastic_net, lasso | 1.37214340782634e-55 | 4101 | — |
| SORBI_3006G190850 | 6 | 54520081–54520661 | hypothetical protein | elastic_net, lasso | 1.37214340782634e-55 | 8316 | — |
| SORBI_3006G190900 | 6 | 54521768–54528010 | hypothetical protein | elastic_net, lasso | 1.37214340782634e-55 | 10003 | — |
| SORBI_3006G190950 | 6 | 54542436–54546965 | hypothetical protein | elastic_net, lasso | 4.47206576067232e-60 | 0 | — |
| SORBI_3006G191000 | 6 | 54550904–54556449 | hypothetical protein | elastic_net, lasso | 4.47206576067232e-60 | 0 | — |
| SORBI_3006G191100 | 6 | 54558467–54564076 | hypothetical protein | elastic_net, lasso | 1.789777212631e-165 | 1121 | — |
| SORBI_3006G191200 | 6 | 54564733–54571518 | hypothetical protein | elastic_net, lasso | 1.789777212631e-165 | 6763 | — |
| SORBI_3006G191400 | 6 | 54572867–54574215 | hypothetical protein | elastic_net, lasso | 1.789777212631e-165 | 4066 | — |
| SORBI_3006G191500 | 6 | 54575936–54579428 | hypothetical protein | elastic_net, lasso | 1.789777212631e-165 | 0 | — |
| SORBI_3006G191600 | 6 | 54579611–54584054 | hypothetical protein | elastic_net, lasso | 1.789777212631e-165 | 0 | — |
| SORBI_3006G191700 | 6 | 54588520–54591502 | Expansin, Al-inducible expansin, Root cell elongatio [Source: Projected from Oryza sativa (Os04g0583500)] | elastic_net, lasso | 1.789777212631e-165 | 0 | — |
| SORBI_3006G191800 | 6 | 54592223–54592847 | hypothetical protein | elastic_net, lasso | 1.789777212631e-165 | 0 | — |
| SORBI_3006G191900 | 6 | 54596778–54602763 | hypothetical protein | elastic_net, lasso | 1.789777212631e-165 | 1962 | — |
| SORBI_3006G192000 | 6 | 54602764–54604098 | Organelle RRM domain-containing protein 6, chloroplastic [Source:Projected from Arabidopsis thaliana (AT1G73530) UniProtKB/Swiss-Prot;Acc:Q9FX45] | elastic_net, lasso | 1.789777212631e-165 | 2502 | — |
| SORBI_3006G192100 | 6 | 54604099–54607085 | hypothetical protein | elastic_net, lasso | 1.789777212631e-165 | 0 | — |
| SORBI_3006G192150 | 6 | 54611812–54612433 | hypothetical protein | elastic_net, lasso | 1.67074726956726e-85 | 1358 | — |
| SORBI_3006G192200 | 6 | 54612740–54615938 | hypothetical protein | elastic_net, lasso | 1.67074726956726e-85 | 0 | — |
| SORBI_3006G192266 | 6 | 54619528–54624676 | hypothetical protein | elastic_net, lasso | 2.18112209769255e-27 | 1898 | — |
| SORBI_3006G192332 | 6 | 54619574–54624871 | hypothetical protein | elastic_net, lasso | 2.18112209769255e-27 | 1703 | — |
| SORBI_3006G192400 | 6 | 54626363–54631210 | hypothetical protein | elastic_net, lasso | 2.18112209769255e-27 | 0 | — |
| SORBI_3006G192500 | 6 | 54637103–54641648 | hypothetical protein | elastic_net, lasso | 9.3732476555089e-19 | 10529 | — |
| SORBI_3006G192600 | 6 | 54641795–54644452 | hypothetical protein | elastic_net, lasso | 9.3732476555089e-19 | 15221 | — |
| SORBI_3006G192700 | 6 | 54644370–54647550 | hypothetical protein | elastic_net, lasso | 9.3732476555089e-19 | 17796 | — |
| SORBI_3006G192800 | 6 | 54647644–54650562 | hypothetical protein | elastic_net, lasso | 9.3732476555089e-19 | 21070 | — |
| SORBI_3006G192900 | 6 | 54651244–54653632 | hypothetical protein | elastic_net, lasso | 9.3732476555089e-19 | 24670 | — |
| SORBI_3006G215100 | 6 | 56326378–56330018 | hypothetical protein | elastic_net, lasso | 1.28896114394538e-13 | 22730 | — |
| SORBI_3006G215200 | 6 | 56332483–56334282 | hypothetical protein | elastic_net, lasso | 1.11166452750557e-23 | 18466 | — |
| SORBI_3006G215300 | 6 | 56334643–56337126 | hypothetical protein | elastic_net, lasso | 1.11166452750557e-23 | 15622 | — |
| SORBI_3006G215400 | 6 | 56339325–56347787 | hypothetical protein | elastic_net, lasso | 1.11166452750557e-23 | 4961 | — |
| SORBI_3006G215500 | 6 | 56350878–56352204 | hypothetical protein | elastic_net, lasso | 1.11166452750557e-23 | 544 | — |
| SORBI_3006G215600 | 6 | 56352751–56361081 | hypothetical protein | elastic_net, lasso | 1.11166452750557e-23 | 0 | — |
| SORBI_3006G215650 | 6 | 56366370–56367384 | hypothetical protein | elastic_net, lasso | 1.11166452750557e-23 | 10561 | — |
| SORBI_3006G215700 | 6 | 56367476–56368969 | hypothetical protein | elastic_net, lasso | 1.11166452750557e-23 | 11667 | — |
| SORBI_3006G215750 | 6 | 56368975–56369589 | hypothetical protein | elastic_net, lasso | 1.11166452750557e-23 | 13166 | — |
| SORBI_3006G215800 | 6 | 56374573–56382035 | hypothetical protein | elastic_net, lasso | 1.11166452750557e-23 | 18764 | — |
| SORBI_3007G097400 | 7 | 19037782–19069720 | hypothetical protein | rrblup | 1.49839528032181e-12 | 0 | rrblup |
| SORBI_3007G098500 | 7 | 19881944–19907409 | Auxin transport protein BIG [Source:Projected from Arabidopsis thaliana (AT3G02260) UniProtKB/Swiss-Prot;Acc:Q9SRU2] | rrblup | 1.85469598597905e-12 | 2892 | rrblup |
| SORBI_3007G098600 | 7 | 20096865–20098414 | Similar to Peroxidase 40 precursor (EC 1.11.1.7) (Atperox P40) [Source: Projected from Oryza sativa (Os08g0302000)] | rrblup | 4.46209602616663e-12 | 24129 | rrblup |
| SORBI_3007G098950 | 7 | 20836937–20840587 | hypothetical protein | rrblup | 4.59451135117081e-17 | 13279 | rrblup |
| SORBI_3007G099000 | 7 | 20894634–20894982 | hypothetical protein | rrblup | 2.58474376434815e-16 | 10150 | rrblup |
| SORBI_3007G099100 | 7 | 20897079–20898077 | hypothetical protein | rrblup | 2.58474376434815e-16 | 7055 | rrblup |
| SORBI_3007G099166 | 7 | 21775365–21796830 | hypothetical protein | rrblup | 2.30891439953282e-13 | 0 | rrblup |
| SORBI_3007G099200 | 7 | 21879885–21885561 | hypothetical protein | rrblup | 4.01032104507935e-13 | 23285 | rrblup |
| SORBI_3007G099500 | 7 | 23108126–23110098 | hypothetical protein | rrblup | 2.61654673387029e-12 | 3718 | rrblup |
| SORBI_3007G099966 | 7 | 23484189–23489364 | hypothetical protein | rrblup | 5.4284125116404e-11 | 3261 | rrblup |
| SORBI_3007G100032 | 7 | 23494090–23497190 | hypothetical protein | rrblup | 5.4284125116404e-11 | 1411 | rrblup |
| SORBI_3007G100100 | 7 | 23502828–23503386 | hypothetical protein | rrblup | 5.4284125116404e-11 | 10149 | rrblup |
| SORBI_3007G100200 | 7 | 23504029–23504493 | hypothetical protein | rrblup | 5.4284125116404e-11 | 11350 | rrblup |
| SORBI_3007G100275 | 7 | 23513503–23515473 | hypothetical protein | rrblup | 5.4284125116404e-11 | 20824 | rrblup |
| SORBI_3007G100500 | 7 | 23739221–23747520 | hypothetical protein | rrblup | 1.0450919930145e-15 | 7229 | rrblup |
| SORBI_3007G100600 | 7 | 23758200–23759601 | hypothetical protein | rrblup | 4.44591237153485e-15 | 22187 | rrblup |
| SORBI_3007G100700 | 7 | 23760836–23762486 | hypothetical protein | rrblup | 4.44591237153485e-15 | 19302 | rrblup |
| SORBI_3007G100800 | 7 | 23932201–23935964 | Cellulose synthase-like protein D4 [Source:Projected from Arabidopsis thaliana (AT4G38190) UniProtKB/Swiss-Prot;Acc:Q9SZL9] | rrblup | 1.97010224914966e-12 | 19850 | rrblup |
| SORBI_3007G100900 | 7 | 23975788–23976761 | hypothetical protein | rrblup | 2.39483479742759e-12 | 0 | rrblup |
| SORBI_3007G101200 | 7 | 24333634–24334230 | hypothetical protein | rrblup | 4.31774029170851e-12 | 21949 | rrblup |
| SORBI_3007G101900 | 7 | 27511206–27511448 | hypothetical protein | rrblup | 1.08999311746095e-12 | 19654 | rrblup |
| SORBI_3007G102000 | 7 | 27541195–27551054 | hypothetical protein | rrblup | 1.08999311746095e-12 | 10093 | rrblup |
| SORBI_3007G102150 | 7 | 27592116–27594116 | hypothetical protein | rrblup | 9.13897294931745e-15 | 9770 | rrblup |
| SORBI_3007G102300 | 7 | 27600722–27601500 | hypothetical protein | rrblup | 9.13897294931745e-15 | 18376 | rrblup |
| SORBI_3007G102400 | 7 | 28030754–28044946 | hypothetical protein | rrblup | 2.49946098172144e-12 | 5548 | rrblup |
| SORBI_3007G102800 | 7 | 28109724–28115479 | hypothetical protein | rrblup | 1.83123258623291e-14 | 18315 | rrblup |
| SORBI_3007G102900 | 7 | 28120176–28123564 | hypothetical protein | rrblup | 1.83123258623291e-14 | 10230 | rrblup |
| SORBI_3007G103000 | 7 | 28360036–28363426 | hypothetical protein | rrblup | 7.46672848253177e-13 | 1127 | rrblup |
| SORBI_3007G103100 | 7 | 28555158–28588738 | hypothetical protein | rrblup | 1.26305224580092e-12 | 14381 | rrblup |
| SORBI_3007G103200 | 7 | 28578049–28578726 | hypothetical protein | rrblup | 5.44769767624743e-12 | 24393 | rrblup |
| SORBI_3007G103400 | 7 | 30410924–30455948 | hypothetical protein | rrblup | 8.69036321101295e-15 | 0 | rrblup |
| SORBI_3007G103600 | 7 | 31999643–32035305 | hypothetical protein | rrblup | 6.82377809146121e-12 | 2226 | rrblup |
| SORBI_3007G112400 | 7 | 43226216–43228535 | hypothetical protein | rrblup | 6.59009875553403e-11 | 22172 | rrblup |
| SORBI_3007G112450 | 7 | 43311769–43313883 | hypothetical protein | rrblup | 3.70024698283358e-11 | 971 | rrblup |
| SORBI_3007G113533 | 7 | 44755705–44757606 | hypothetical protein | rrblup | 2.10198290036536e-13 | 23292 | rrblup |
| SORBI_3007G113566 | 7 | 44886711–44888664 | hypothetical protein | rrblup | 2.23713669972838e-13 | 2298 | rrblup |
| SORBI_3007G113600 | 7 | 44889350–44919907 | hypothetical protein | rrblup | 2.23713669972838e-13 | 0 | rrblup |
| SORBI_3007G113900 | 7 | 46103134–46116346 | hypothetical protein | rrblup | 1.30256266076754e-11 | 7955 | rrblup |
| SORBI_3007G113950 | 7 | 47226080–47227909 | hypothetical protein | rrblup | 4.88294940889802e-11 | 19032 | rrblup |
| SORBI_3007G114100 | 7 | 47704391–47706179 | hypothetical protein | rrblup | 1.08081811779842e-11 | 5771 | rrblup |
| SORBI_3009G089800 | 9 | 16832801–16835603 | hypothetical protein | rrblup | 1.30132224832056e-12 | 22699 | rrblup |
| SORBI_3009G090250 | 9 | 17100549–17102069 | hypothetical protein | cnn, rrblup | 7.76298637353004e-14 | 16739 | cnn, rrblup |
| SORBI_3009G090500 | 9 | 17696052–17703851 | hypothetical protein | rrblup | 2.46781860271899e-12 | 14621 | rrblup |
| SORBI_3009G090566 | 9 | 17738975–17742644 | hypothetical protein | rrblup | 2.46781860271899e-12 | 20503 | rrblup |
| SORBI_3009G090632 | 9 | 17739667–17740777 | hypothetical protein | rrblup | 2.46781860271899e-12 | 21195 | rrblup |
| SORBI_3009G091101 | 9 | 18738366–18740094 | hypothetical protein | rrblup | 2.38338909227871e-13 | 3001 | rrblup |
| SORBI_3009G091300 | 9 | 19059371–19080736 | hypothetical protein | rrblup | 7.49666703670691e-13 | 14525 | rrblup |
| SORBI_3009G091800 | 9 | 20059128–20070827 | Protein PLASTID TRANSCRIPTIONALLY ACTIVE 16, chloroplastic [Source:Projected from Arabidopsis thaliana (AT3G46780) UniProtKB/Swiss-Prot;Acc:Q9STF2] | rrblup | 4.95594622411333e-12 | 19881 | rrblup |
| SORBI_3009G091900 | 9 | 20101987–20103941 | hypothetical protein | cnn | 2.52518336801482e-11 | 17749 | cnn |
| SORBI_3009G092020 | 9 | 20876809–20880575 | hypothetical protein | cnn | 1.52069620606308e-11 | 11497 | cnn |
| SORBI_3009G092060 | 9 | 20880187–20895784 | hypothetical protein | cnn | 1.52069620606308e-11 | 14875 | cnn |
| SORBI_3009G092100 | 9 | 20912936–20928927 | WRKY DNA-binding protein 55 [Source:Projected from Arabidopsis thaliana (AT2G40740) TAIR;Acc:AT2G40740] | rrblup | 7.17449752709526e-12 | 0 | rrblup |
| SORBI_3009G092200 | 9 | 21310202–21311865 | hypothetical protein | rrblup | 7.55515151874886e-13 | 3045 | rrblup |
| SORBI_3009G092300 | 9 | 21310753–21313505 | hypothetical protein | rrblup | 7.55515151874886e-13 | 3596 | rrblup |
| SORBI_3009G092400 | 9 | 21413741–21434686 | hypothetical protein | rrblup | 1.07090523441451e-12 | 15069 | rrblup |
| SORBI_3009G092850 | 9 | 22351928–22353739 | hypothetical protein | rrblup | 7.01500107385182e-11 | 20055 | rrblup |
| SORBI_3009G092900 | 9 | 22359515–22368842 | hypothetical protein | rrblup | 7.01500107385182e-11 | 4952 | rrblup |
| SORBI_3009G093100 | 9 | 22875390–22878858 | ABC1K3 [Source:Projected from Arabidopsis thaliana (AT1G79600) UniProtKB/TrEMBL;Acc:A0A178WNJ7] | rrblup | 7.49798332192661e-15 | 11494 | rrblup |
| SORBI_3009G093400 | 9 | 23438567–23445608 | hypothetical protein | rrblup | 5.25367634395176e-11 | 24210 | rrblup |
| SORBI_3009G093800 | 9 | 23767368–23769436 | hypothetical protein | rrblup | 8.42336011477248e-13 | 10118 | rrblup |
| SORBI_3009G094800 | 9 | 25811807–25822348 | hypothetical protein | rrblup | 3.67407401075659e-13 | 0 | rrblup |
| SORBI_3009G094900 | 9 | 25836694–25845683 | hypothetical protein | rrblup | 3.67407401075659e-13 | 19696 | rrblup |
| SORBI_3009G095100 | 9 | 26576131–26578299 | hypothetical protein | rrblup | 2.92771215144371e-12 | 167 | rrblup |
| SORBI_3009G095200 | 9 | 26582129–26583011 | hypothetical protein | rrblup | 2.92771215144371e-12 | 6165 | rrblup |
| SORBI_3009G095300 | 9 | 26591015–26592055 | hypothetical protein | rrblup | 2.92771215144371e-12 | 15051 | rrblup |
| SORBI_3009G095560 | 9 | 26980037–26981918 | hypothetical protein | rrblup | 2.69773308802004e-11 | 14664 | rrblup |
| SORBI_3009G096100 | 9 | 32785573–32812113 | Ribonuclease 3-like protein 2 [Source:Projected from Arabidopsis thaliana (AT3G20420) UniProtKB/Swiss-Prot;Acc:Q9LTQ0] | rrblup | 1.47288034812585e-11 | 0 | rrblup |
| SORBI_3009G098000 | 9 | 35676708–35679092 | hypothetical protein | rrblup | 1.27128161424523e-12 | 12091 | rrblup |
| SORBI_3009G098150 | 9 | 36133738–36137444 | hypothetical protein | rrblup | 2.68997811290789e-12 | 0 | rrblup |
| SORBI_3009G098400 | 9 | 36828333–36830399 | hypothetical protein | cnn | 1.38424020206006e-12 | 2191 | cnn |
| SORBI_3009G099000 | 9 | 38258489–38275612 | hypothetical protein | rrblup | 5.96711341256889e-11 | 17580 | rrblup |
| SORBI_3009G099050 | 9 | 38261040–38273303 | hypothetical protein | rrblup | 5.96711341256889e-11 | 20131 | rrblup |
| SORBI_3009G099600 | 9 | 38869328–38871647 | hypothetical protein | rrblup | 7.77931635770062e-11 | 7757 | rrblup |
| SORBI_3009G102000 | 9 | 40738795–40753434 | hypothetical protein | cnn | 9.257715884914e-13 | 22272 | cnn |
| SORBI_3009G102100 | 9 | 40782670–40786228 | hypothetical protein | cnn | 9.257715884914e-13 | 6964 | cnn |
| SORBI_3009G102200 | 9 | 40793804–40795986 | hypothetical protein | cnn | 9.257715884914e-13 | 18098 | cnn |
| SORBI_3009G102250 | 9 | 40796385–40796699 | hypothetical protein | cnn | 9.257715884914e-13 | 20679 | cnn |
| SORBI_3009G102300 | 9 | 40797086–40803651 | hypothetical protein | cnn | 9.257715884914e-13 | 21380 | cnn |
