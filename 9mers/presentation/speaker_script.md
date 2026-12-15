# Speaker script: 9-mer HLA-I presentation prediction

Target length **20:00** for 35 slides, written to be spoken in English at a relaxed pace of about 120 words per minute (about 2,400 words, which leaves room for pauses on the tables). Each slide has its time budget, what to point at, and the words to say. Numbers are the ones printed on the slides (means over 3 seeds, held-out proteins, N2 decoys, chance AUPRC 0.048).

## Timing plan

| Slide | Title | Time | Cumulative |
|---|---|---|---|
| 1 | Title | 0:33 | 0:33 |
| 2 | Outline | 0:15 | 0:48 |
| 3 | Part 1 divider | 0:05 | 0:53 |
| 4 | HLA class I antigen presentation | 0:50 | 1:43 |
| 5 | Anchors and polymorphism | 0:45 | 2:28 |
| 6 | Why presentation prediction matters | 0:25 | 2:53 |
| 7 | Four gaps in the existing tools | 0:45 | 3:38 |
| 8 | Proposed framework | 0:35 | 4:13 |
| 9 | Part 2 divider | 0:05 | 4:18 |
| 10 | Data collected from source | 0:35 | 4:53 |
| 11 | Splitting by source protein | 0:50 | 5:43 |
| 12 | Negatives are decoys, chosen three ways | 0:50 | 6:33 |
| 13 | Architecture: ESM C + GATv2 | 1:00 | 7:33 |
| 14 | Evaluation metrics | 0:40 | 8:13 |
| 15 | Experiments overview | 0:20 | 8:33 |
| 16 | Part 3 divider | 0:10 | 8:43 |
| 17 | A - Ablation | 1:00 | 9:43 |
| 18 | B - Representation, allele-free | 0:20 | 10:03 |
| 19 | B - Representation, allele-reliant | 0:50 | 10:53 |
| 20 | C - Classifier, allele-free | 0:20 | 11:13 |
| 21 | C - Classifier, allele-reliant | 0:40 | 11:53 |
| 22 | D - Decoy definition | 0:45 | 12:38 |
| 23 | E - Allele encoding | 0:50 | 13:28 |
| 24 | F - Data after the cut-off | 0:35 | 14:03 |
| 25 | G - Anchor rediscovery | 0:45 | 14:48 |
| 26 | H - Study leakage | 0:35 | 15:23 |
| 27 | L - Leave-one-allele-out | 0:45 | 16:08 |
| 28 | T - Depth and heads | 0:20 | 16:28 |
| 29 | T - Width and window | 0:20 | 16:48 |
| 30 | T - Dropout and head width | 0:12 | 17:00 |
| 31 | T - Optimisation | 0:20 | 17:20 |
| 32 | Part 4 divider | 0:05 | 17:25 |
| 33 | Why a frozen PLM does not help 9-mers | 1:00 | 18:25 |
| 34 | Limitations | 0:35 | 19:00 |
| 35 | Conclusions and next steps | 1:00 | 20:00 |

Parts: introduction slides 1-8 (4:13), methods 9-15 (4:20), results 16-31 (8:47), discussion 32-35 (2:40). Checkpoints (time at the END of the slide): slide 8 at 4:13, slide 15 at 8:33, slide 19 at 10:53, slide 27 at 16:08, slide 31 at 17:20. If you are more than 1 minute late at slide 27, shorten slides 28 to 31 to one sentence.

## Slide by slide

### Slide 1 - Title  (0:33)

*On screen / point at:* Title slide.

Good morning, everyone. My name is Cao Tien Anh. My topic is predicting whether a nine-residue peptide is naturally presented by an HLA class I molecule. The main question is simple: does a protein language model really help? I compare a frozen ESM C encoder feeding a graph attention network, GATv2, against plain one-hot input. And I built the whole dataset myself from the original sources, without using anyone's packaged dataset.

### Slide 2 - Outline  (0:15)

*On screen / point at:* Four parts on screen.

The talk has four parts. First, the problem and four gaps in existing work. Second, the data and the models. Third, nine experiments plus a hyperparameter sweep. Fourth, the discussion, limitations and conclusions.

### Slide 3 - Part 1 divider  (0:05)

*On screen / point at:* Section slide: do not linger.

Let me start with the biology and the problem.

### Slide 4 - HLA class I antigen presentation  (0:50)

*On screen / point at:* Animation: the same peptide fits one groove, not the other.

The task is always about a pair: a peptide and an allele. Each HLA class I allele has a groove with pockets that hold the anchor residues of the peptide. For HLA-A*02:01 the anchors are at positions 2 and 9. The same peptide, GILGFVFTL, fits the groove of A*02:01 and gets a high probability, but it does not fit the pockets of C*05:01, so the answer changes with the allele. A decoy with unsuitable anchors fits neither. The label comes from mass spectrometry: a ligand eluted from the cell surface has already survived the proteasome and TAP, so those steps are folded into the label. The probabilities shown are illustrative.

### Slide 5 - Anchors and polymorphism  (0:45)

*On screen / point at:* Left: anchors P2 and P9. Right: four alleles cycling.

Two facts about the groove shape the whole model. First, the anchors: pocket B under position 2 and pocket F under position 9 decide most of the binding, while the middle of the peptide bulges toward the T-cell receptor. So a model that has really learned presentation should find P2 and P9 on its own. That is experiment G. Second, polymorphism: each allele lines the pockets with different residues, so it prefers different anchors, and HLA-C*05:01 even moves the first anchor to position 3. So the model must know which allele it is looking at. That is experiments E and L.

### Slide 6 - Why presentation prediction matters  (0:25)

*On screen / point at:* Three application icons.

Why does this matter? Three applications. Personalised cancer vaccines, where T cells only see a tumour peptide if it is presented. Infectious-disease vaccines, where we want epitopes that are really presented. And autoimmunity, with B*27:05 as the classic example. In all three, binding affinity alone is not enough.

### Slide 7 - Four gaps in the existing tools  (0:45)

*On screen / point at:* Four numbered gaps, leakage figure below.

The existing tools are strong, but four points are still unclear, and each one becomes an experiment. One: every paper defines negatives differently, so scores cannot be compared. Two: leakage. Two 9-mers from the same protein can share up to eight of nine residues, so a peptide-level split lets the model see the test peptide. Three: little testing on unseen alleles or newer data. Four: it is unclear whether a protein language model helps for 9-mers, because these models are trained on whole proteins.

### Slide 8 - Proposed framework  (0:35)

*On screen / point at:* Four-stage framework figure.

This is the whole framework in one picture. Stage one is data collection from IEDB and UniProt, with protein-level splitting and decoys. Stage two is the frozen ESM C encoder, a projection to 64 dimensions and a position embedding. Stage three is three GATv2 layers on a graph of peptide nodes. Stage four is an MLP head that outputs the probability of presentation. I will go through each part now.

### Slide 9 - Part 2 divider  (0:05)

*On screen / point at:* Section slide.

Part two: materials and methods.

### Slide 10 - Data collected from source  (0:35)

*On screen / point at:* Filtering table; read the bottom line.

Everything was downloaded from IEDB and UniProt and processed by me. Every filtering step logs its row count, so the dataset can be rebuilt exactly. It starts at 6.46 million rows. Removing MHC class II is the biggest cut, and positives use mass spectrometry only. That leaves 1.32 million unique peptide-allele pairs. Restricting to 9-mers and 37 alleles gives 20,439 positives from 125 studies. With twenty decoys of each of three types per positive, the final table has 1,227,194 rows.

### Slide 11 - Splitting by source protein  (0:50)

*On screen / point at:* Four steps left, evaluation-set table right.

This is the main difference from earlier work: the unit of splitting is the source protein, not the peptide. I map each positive to its protein by exact matching, merge proteins that share peptides with union-find, cluster them with MMseqs2 at 30 percent identity, and split by cluster. Groups larger than a quarter of the pool are dropped. That gives three test sets: held-out proteins with 4,154 positives; three alleles never seen in training with 577 positives; and a small set of 245 positives from studies published after the cut-off, where chance is higher, 0.064.

### Slide 12 - Negatives are decoys, chosen three ways  (0:50)

*On screen / point at:* Three decoy types N1, N2, N3.

Mass spectrometry cannot prove that a peptide is not presented, so I call the negatives decoys. There are three types, and each blocks a different shortcut. N1 is a random 9-mer from the proteome. N2 is another 9-mer from the same source protein, so the model cannot just recognise the protein. N3 is the positive with its residues shuffled: same composition, so only position can tell them apart. Each positive gets twenty decoys of each type, so chance AUPRC is 0.048. I did not use IEDB's own negatives, because nearly all sit on one allele and almost 7,000 pairs contradict positives.

### Slide 13 - Architecture: ESM C + GATv2  (1:00)

*On screen / point at:* Architecture figure; trace it left to right.

This is the main model. The peptide goes through ESM C 600 million, which stays frozen: its embeddings are computed once and cached. I drop the start and end tokens, keep one 1,152-dimensional vector per residue, project it to 64 dimensions and add a learned position embedding. The allele is encoded by its 34-residue groove pseudosequence, flattened and projected into one extra node. So the graph has ten nodes: nine peptide positions linked to neighbours within two positions, and one allele node linked to all of them. Three GATv2 layers pass messages, then the nine peptide nodes are flattened to 576 numbers and an MLP outputs one logit. The allele-free variant simply removes the allele node, so comparing the two measures what the allele is worth. Later I also swap ESM C for one-hot input.

### Slide 14 - Evaluation metrics  (0:40)

*On screen / point at:* AUPRC, AUC, confusion matrix.

Two kinds of metrics. The main one is AUPRC, the area under the precision-recall curve. It needs no threshold, and its chance level is the share of positives, 0.048. AUC measures ranking, with chance at 0.5. The others need a threshold, which I set on validation to reach about 90 percent precision, as in real use where you pick a few candidates to synthesise: sensitivity, precision, accuracy and MCC. Accuracy alone misleads, because saying no to everything already scores 0.952. All numbers are means over three seeds.

### Slide 15 - Experiments overview  (0:20)

*On screen / point at:* Ten experiment cards A to T.

Ten experiments follow, in this order. A to C compare the input, the representation and the classifier. D is the decoy definition. E and L look at the allele. F, G and H test newer data, anchor positions and whole-study splits. T is the hyperparameter sweep.

### Slide 16 - Part 3 divider  (0:10)

*On screen / point at:* Section slide.

Part three: results. Every number is a mean over three seeds, on held-out proteins with N2 decoys. Chance AUPRC is 0.048.

### Slide 17 - A - Ablation  (1:00)

*On screen / point at:* Two tables: allele-free on top, allele-reliant below.

Experiment A asks whether the input and the classifier each pay their way, with and without the allele. Amino-acid composition has no position, so even GATv2 only reaches 0.17. A linear model reaches 0.572 on one-hot and on ESM C alike, so ESM C adds nothing for a linear model, and a linear model cannot use the allele at all: free and reliant are the same. GATv2 on ESM C goes from 0.590 to 0.807 with the allele, a gain of 0.22. On one-hot it goes from 0.670 to 0.865. So position and a non-linear classifier are both needed, but ESM C is not: one-hot beats it by 0.058. On this slide the threshold maximises F1, because the weakest models never reach 90 percent precision.

### Slide 18 - B - Representation, allele-free  (0:20)

*On screen / point at:* Eight encoders, allele hidden.

Experiment B, allele hidden, so the model sees only the peptide. One-hot and BLOSUM62 lead at about 0.67. ESM-2 follows, and ESM C is among the lowest at 0.59 to 0.60. All models are weak here, so the point is simply that no PLM gets an advantage.

### Slide 19 - B - Representation, allele-reliant  (0:50)

*On screen / point at:* Same eight encoders, now with the allele.

With the allele, the classifier is fixed as GATv2 and only the representation changes. One-hot reaches 0.863 and BLOSUM62 0.864, the same within the seed spread. ESM-2 is slightly lower: 0.852 at 150 million parameters and 0.854 at 650 million. ProtT5 is 0.832, ESM C 0.814 and 0.808, and ProtBert 0.784. Size does not help in either family. ESM C, the model in the title, is about 0.05 below one-hot, and its recall at 90 percent precision is 0.47 against 0.63.

### Slide 20 - C - Classifier, allele-free  (0:20)

*On screen / point at:* Seven classifiers, one-hot, allele hidden.

Experiment C without the allele: the classifiers are close. GATv2 and GAT lead at 0.673 and 0.671, the CNN is at 0.638, and BiLSTM is last at 0.596. The spread is small compared with what the allele adds.

### Slide 21 - C - Classifier, allele-reliant  (0:40)

*On screen / point at:* Same classifiers with the allele.

With the allele, graph attention leads: GATv2 at 0.865 and GAT at 0.861. GATv2 beats GAT by only 0.004, inside the seed spread, so I claim at least as good, not better. The CNN follows at 0.826, then ConvNeXt and ConvNeXt V2, and mCNN and BiLSTM at 0.762, about 0.10 below GATv2. mCNN is among the weakest. Accuracy only runs from 0.967 to 0.979, which is why I rely on AUPRC.

### Slide 22 - D - Decoy definition  (0:45)

*On screen / point at:* 3 by 3 matrix, N3 column.

Experiment D answers the first gap. Rows are the decoy type used for training, columns the type used for testing. Look at the N3 column, the shuffled peptides, where only position separates positives from decoys. A model trained on N1 or N2 drops from about 0.86 to 0.57 or 0.58 there. So testing on a single decoy type can overstate the score by 0.29. Training on N3 is the most robust, but it costs 0.11 on N2. Because every paper defines negatives differently, scores across tools are not comparable.

### Slide 23 - E - Allele encoding  (0:50)

*On screen / point at:* Six rows: none, identity, pseudosequence; seen vs unseen.

Experiment E: same peptides, same GATv2; only what the model is told about the allele changes. Knowing the allele is worth plus 0.19. On seen alleles, identity and pseudosequence tie at about 0.864. On three unseen alleles they split. The pseudosequence reaches 0.547, above no allele at 0.478, while the identity embedding collapses to 0.324, below the model that knows nothing, because a new allele has no learned embedding. The pseudosequence describes the groove itself, so it transfers.

### Slide 24 - F - Data after the cut-off  (0:35)

*On screen / point at:* Three models, two test sets.

Experiment F tests studies published after the cut-off. Every model loses 0.15 to 0.19 AUPRC and the ranking is unchanged, so this is a hard problem on data unlike the training set, not a broken model. GATv2 with the allele falls from 0.865 to 0.673, still far above the logistic-regression floor at 0.414 and chance at 0.064. The caveat: only 245 positives from five alleles.

### Slide 25 - G - Anchor rediscovery  (0:45)

*On screen / point at:* Table of top-2 positions per allele.

Experiment G asks whether the model learns presentation biology or dataset artefacts. I mutate one position at a time and measure how far the score drops. For 21 of 23 alleles, the two most important positions are P2 and P9, in all three seeds. The two exceptions are HLA-C*04:01 and C*05:01, where P3 ranks above P2; both are HLA-C alleles. The anchor positions are not in the labels, the features or the loss, yet they come out on top.

### Slide 26 - H - Study leakage  (0:35)

*On screen / point at:* Table plus four-bar chart.

Experiment H holds out whole studies, because splitting by protein can still put the same lab, cell line and instrument on both sides. The score falls from 0.865 to 0.693, a cost of 0.17, and chance is much lower here, 0.024. Putting the four test settings together, the score spans 0.55 to 0.87: the number you publish depends on the split you choose.

### Slide 27 - L - Leave-one-allele-out  (0:45)

*On screen / point at:* Table by allele class.

Experiment L goes further than E. For each of 23 alleles in turn, I remove it from training and test on it. Averaged over the alleles, the pseudosequence gives 0.681 when unseen against 0.873 when seen, a price of 0.19, while identity falls from 0.873 to 0.465. Alleles are grouped by how many groove residues differ from their nearest neighbour. Twin alleles gain 0.15 over no allele information, intermediate ones 0.14, and isolated ones only 0.03, where there is no close relative to borrow from.

### Slide 28 - T - Depth and heads  (0:20)

*On screen / point at:* Two small tables.

Experiment T, the hyperparameter sweep, changes one parameter at a time. Depth hardly matters: one, two and three layers are equal at about 0.864, and only four layers loses about 0.009. Four to eight heads are equal; one or two heads lose about 0.009.

### Slide 29 - T - Width and window  (0:20)

*On screen / point at:* Two small tables.

Width 64 is the sweet spot: 32 loses 0.008, 128 loses 0.012, and 256 collapses to 0.796 with a large seed spread. The attention window barely matters. A window of 1 already works, which suggests the allele node carries most of the long-range information.

### Slide 30 - T - Dropout and head width  (0:12)

*On screen / point at:* Two small tables.

Regularisation barely matters: every dropout and head-width variant is within 0.008 of the default.

### Slide 31 - T - Optimisation  (0:20)

*On screen / point at:* Learning rate and weight decay.

Optimisation: a learning rate of 0.001 gives the best AUPRC of the sweep, 0.8689, but only 0.004 above the default, about one seed deviation, so I treat it as a tie. A rate of 0.005 loses 0.03, and weight decay only hurts. I keep the default.

### Slide 32 - Part 4 divider  (0:05)

*On screen / point at:* Section slide.

Part four: discussion and conclusion.

### Slide 33 - Why a frozen PLM does not help 9-mers  (1:00)

*On screen / point at:* Three numbered reasons, then two side cards.

Why does a frozen PLM not help for 9-mers? Three reasons, in order of importance. One: one-hot already describes a 9-mer completely. Nine positions times twenty letters is all the information, and a PLM can only re-encode it. Two: ESM-2 and ESM C are trained on whole proteins, and nine free residues are far outside that distribution, with no context to attend to. Three: the objective is wrong. These models learn an evolutionary signal, while presentation is a physicochemical fit into pockets B and F. Size is not the explanation: going from 150 to 650 million moves nothing, and ESM C is no better at 600 million than at 300. But the PLM is not useless: a linear model reaches 0.572 on ESM C against 0.105 on composition, so it captures real chemistry.

### Slide 34 - Limitations  (0:35)

*On screen / point at:* Three numbered limitations.

Three limitations. One: decoys are not verified negatives, and experiment D shows this choice moves the score by up to 0.29. Two: my conclusion is about a frozen PLM. MUNIS fine-tunes ESM-2 end to end, and I claim nothing about fine-tuning. Three: the special test sets are small. The unseen-allele set has three alleles, and B*27:05 supplies 292 of its 577 positives. The post-cut-off set has 245 positives and five alleles.

### Slide 35 - Conclusions and next steps  (1:00)

*On screen / point at:* Three take-homes, two next steps.

To conclude, three lessons about method, not a better tool. One: splitting by source protein is the right unit. Two: a frozen PLM does not help 9-mers, and a bigger one does not help more. On the same GATv2, one-hot reaches 0.863, ESM-2 0.854 and ESM C 0.808. Three: architecture, allele encoding and evaluation design matter more than representation. The classifier moves the score by about 0.10, the allele by 0.19, the decoy type by 0.29 and the split by up to 0.32. Next, I will benchmark against NetMHCpan-4.1 and MHCflurry 2.0 on the same test proteins, and extend to lengths 8, 10 and 11. Thank you. I welcome your questions.

## Likely questions and short answers

**Q. Why is the ESM C result a negative result, and is it fair?**  
Fair for this setting: same GATv2, same data, same splits, frozen encoder, only the input changes. I only claim a frozen PLM does not help 9-mers. Fine-tuning (as MUNIS does) is not tested, so it may still help. Evidence on slide 19: one-hot 0.863, ESM-2 0.854, ESM C 0.808; size does not help in either family.

**Q. Why use AUPRC and not accuracy?**  
With twenty decoys per positive, predicting 'no' for everything scores 0.952 accuracy. AUPRC has a clear chance level of 0.048 and needs no threshold; sensitivity, precision and MCC are reported at a validation threshold for 90 percent precision.

**Q. Why do slide 17 and the other slides use different thresholds?**  
Slide 17 uses the threshold that maximises F1 on validation, because the weakest models (amino-acid composition) never reach 90 percent precision and would show blanks. AUPRC and AUC do not depend on the threshold, so they are comparable across all slides.

**Q. Are your negatives real negatives?**  
No. Mass spectrometry cannot prove absence, so they are decoys. Experiment D shows the choice matters (up to 0.29 on the shuffled decoys); I used three decoy types and report N2 as the main set.

**Q. How do you know the split is not leaking?**  
The unit is the protein cluster (30 percent identity, MMseqs2), so paralogs and isoforms travel together. Experiment H goes further and holds out whole studies: the score drops from 0.865 to 0.693, which is the price of removing lab and instrument effects.

**Q. Why does the identity encoding fail on new alleles?**  
It is a learned lookup table over the 34 training alleles; a new allele has no learned vector (leave-one-allele-out uses the average embedding). The pseudosequence describes the groove residues, so a new allele that resembles known ones transfers: 0.547 versus 0.324 on unseen alleles.

**Q. Did you compare to NetMHCpan or MHCflurry?**  
Not yet: it is the first next step, on the same held-out test proteins. This work is a controlled comparison of inputs and design choices, not a claim of a better tool.

## Check before presenting

- Slide 17 (A) uses the F1 threshold; slides 14 and 18 to 31 use the 90 percent precision threshold. The footnote on slide 17 says so; say it once aloud.
- The same model shows slightly different values on slides 17 and 19 (one-hot + GATv2 with allele: 0.8650 and 0.8627; ESM C: 0.8069 and 0.8077) because they come from different runs. Round to 0.86 and 0.81 if asked.
- The T slides show the allele-reliant sweep only. The allele-free sweep exists (best by validation: attention dropout 0.3, +0.014 test) if someone asks whether the defaults also suit the allele-free model.
- Keep slides 3, 9, 16 and 32 to 10 seconds or less; they are only section markers.
