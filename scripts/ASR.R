#Ancesteral state reconstuction for S. veraevensoniae species description 
#14.Dec.2026
R.version.string
#version #Running R version 4.6.0

#set directory
setwd("")

#make reproducible
set.seed(666)

#load libs
library("phytools")
library("ape")
library("quadprog")
library("devtools")
library("phangorn")
library("ggtree")

packageVersion("phytools"); packageVersion("ape")

state_df_iq<- read.csv("Suillus_trait_states_IQ_36taxa.csv")

#read in tree
phy_iq<- as.character(state_df_iq[1,4])
phy_iq<- read.tree(text = phy_iq)

#read in the state data
host_state_df <- data.frame(taxa=state_df_iq$X, host_state=(state_df_iq[,3]))

x2<- host_state_df[,2] 
x3<-setNames(host_state_df[,2],host_state_df[,1])


##re-root
#OG tree
basic_tree <- 
  ggtree(tr = phy_iq, 
         layout  = 'rectangular')
plot(basic_tree + geom_tiplab(size = 1, align = TRUE, linesize = .25, linetype = 3))

#root w/ outgroup
phy_iq_rooted <- root(phy_iq, outgroup = "Rhitru1", resolve.root = TRUE)

#check that the rooting, and that it's fully bifurcating
is.rooted(phy_iq_rooted); is.binary(phy_iq_rooted)
#check that the tips match states (hosts)
setequal(phy_iq_rooted$tip.label, names(x3))
#check state counts (hosts)
table(x3)

#check basic tree 
basic_tree2 <- 
  ggtree(tr = phy_iq_rooted, 
         layout  = 'rectangular')
basic_tree2 + geom_tiplab(size = 1, align = TRUE, linesize = .25, linetype = 3)


### make a simmap to connect chr states to tips ###
simmap_iq <- make.simmap(phy_iq_rooted, x3)

#link the host states
states_iq<-getStates(simmap_iq,"tips")

#set color pallet: 
#(#F2E6D8 = cream = Hard Pine)
#(#AD8286 = light rose = Larix)
#(#64273B = dark rose = Other)
#(#3E4C63 = dark blue = Pseudotsuga)
#(#82ABBA = light blue = Soft Pine)
palette = c("#F2E6D8", "#AD8286", "#64273B", "#3E4C63", "#82ABBA")
scales::show_col(palette); palette


#add neglagble length to zero-length branchs (from rooting) to avoid error
dst<-phy_iq_rooted
dst$edge.length[dst$edge.length==0]<-max(nodeHeights(phy_iq_rooted))*1e-6

##choose model
# equal rates model 
fitER<-fitMk(dst,states_iq,model="ER")
fitER
plot(fitER)

# SYM
fitSYM<-fitMk(dst,states_iq,model="SYM")
fitSYM
plot(fitSYM, show.zeros=FALSE)

# ARD 
fitARD<-fitMk(dst,states_iq,model="ARD")
fitARD
plot(fitARD,show.zeros=FALSE)

#get AIC
AIC_iq<-setNames(sapply(list(fitER,fitSYM,fitARD),AIC),c("ER","SYM","ARD"))
AIC_iq
aic.w(AIC_iq)

##ER wins with lowest ACI = 82, and highest Akaike weight = 0.94
#AIC_iq
#ER       SYM       ARD 
#82.07463  87.74970 100.00365 
#aic.w(AIC_iq)
#ER        SYM        ARD 
#0.94455671 0.05532251 0.00012078 



#ancestral states under ER (renamed so fitER stays the fitMk model)
anc_ace <- ace(states_iq, dst, type = "discrete", model = "ER")
anc_ace

#Suillus crown node (MRCA of all Suillus) and the S. veraevensoniae nodes
suillus_crown <- getMRCA(dst, setdiff(dst$tip.label, "Rhitru1"))
vera_ml_node  <- getMRCA(dst, c("SuiFC429_1", "Suidec1", "Suipic1"))
vera_clade    <- getMRCA(dst, c("SuiFC429_1", "Suiame1"))
n_tip <- Ntip(dst)
round(anc_ace$lik.anc[c(suillus_crown, vera_ml_node, vera_clade) - n_tip, ], 3)

#cross-check against phytools marginal reconstruction from the fitMk ER model
anc_ancr <- ancr(fitMk(dst, states_iq, model = "ER"))
max(abs(anc_ancr$ace - anc_ace$lik.anc))   #near 0 = the two agree



### now plot that shit ###
#(Hard_pine = cream, Larix = light rose, Other = dark rose, Pseudotsuga = dark blue, Soft_pine = light blue)
host_states <- sort(unique(states_iq))
cols <- setNames(c("#F2E6D8", "#AD8286", "#64273B", "#3E4C63", "#82ABBA"), host_states)
cols
#fix orientation
cw <- ladderize(dst, right = FALSE)
#twist node so S. tomentosus clade is above the S. veraevensoniae/americanus clade
cw <- ape::rotate(cw, getMRCA(cw, c("SuiFC429_1", "Suitom1")))
#renumber in drawing order (plotTree needs this)
cw <- read.tree(text = write.tree(cw))
#twist node so discolor below its sister group (plorans ... tomentosus), then renumber again
cw <- ape::rotate(cw, getMRCA(cw, c("Suidis1", "Suitom1")))
cw <- read.tree(text = write.tree(cw))
match("Suidis1", cw$tip.label) - match("Suibov1", cw$tip.label)   #1 = discolor sits just above bovinus
all.equal(dst, cw, use.edge.length = TRUE)                        #TRUE = same tree, only drawn differently
#recompute ancestral states on this exact tree so the pies match its node numbers
anc_plot <- ace(states_iq, cw, type = "discrete", model = "ER")
#check
all.equal(anc_plot$loglik, anc_ace$loglik)   #TRUE = same reconstruction as anc_ace
#copy the tree with full species names for the tip labels
cw_named <- cw
cw_named$tip.label <- state_df_iq$X.1[match(cw$tip.label, state_df_iq$X)]
any(is.na(cw_named$tip.label))               #FALSE = every tip got a name
#focal species in bold italic (font 4), all others italic (font 3)
focal_font <- ifelse(cw$tip.label == "SuiFC429_1", 4, 3)
#save output (drawn straight into a fixed-size PDF so pies stay round; change width/height here)
pdf("Suillus_tree_w_reconstruction.pdf", width = 7, height = 8)
#plot the tree with tips aligned (fsize sets the room left for names; keep it equal to the tip label cex below)
par(fg = "transparent")
plotTree(cw_named, fsize = 0.6, lwd = 0.9)
obj <- get("last_plot.phylo", envir = .PlotPhyloEnv)
par(fg = "black")
text(rep(max(obj$xx[1:Ntip(cw)]), Ntip(cw)), obj$yy[1:Ntip(cw)],
     labels = cw_named$tip.label, font = focal_font, pos = 4, cex = 0.6)
for (i in 1:Ntip(cw)) lines(c(obj$xx[i], max(obj$xx[1:Ntip(cw)])),
                            rep(obj$yy[i], 2), lty = "dotted")
#ancestral host probabilities at nodes, skipping the root (node Ntip+1 = row 1; it duplicates the Suillus crown across a ~0 length branch)
nodelabels(node = 2:cw$Nnode + Ntip(cw), pie = anc_plot$lik.anc[-1, ],
           piecol = cols[colnames(anc_plot$lik.anc)], cex = 0.5)
#observed host at tips (in the plotted tip order)
tiplabels(pie = to.matrix(states_iq[cw$tip.label], host_states), piecol = cols, cex = 0.2)
#branch support (SH-aLRT / UFBoot) from the plotted tree, skipping the root (labelled "Root", no support value)
nodelabels(cw$node.label[-1], node = 2:cw$Nnode + Ntip(cw), adj = c(1.5, -0.8), frame = "none", cex = 0.3)
#host legend: rename and order labels with genus/subgenus names in italics
legend_order <- c("Soft_pine", "Hard_pine", "Larix", "Other", "Pseudotsuga")
legend_labels <- expression("Soft pine (" * italic(Pinus) * " subg. " * italic(Strobus) * ")",
                            "Hard pine (" * italic(Pinus) * " subg. " * italic(Pinus) * ")",
                            italic(Larix),
                            "Other",
                            italic(Pseudotsuga))
legend("topleft", inset = c(0.01, 0.01), legend = legend_labels, fill = cols[legend_order],
       border = "black", bty = "n", cex = 0.8)
dev.off()


### compare ML vs wASTRAL ###
#read wASTRAL tree (node labels = q1 quartet support), root on outgroup, drop branch lengths (coalescent units, tips have none)
ast <- read.tree("S_veraevensoniae.wastral_q1.tre")
ast <- root(ast, outgroup = "Rhitru1", resolve.root = TRUE)
ast$edge.length <- NULL
ast$node.label[ast$node.label == "Root"] <- ""
#ML tree as cladogram so the two are comparable
ml <- cw
ml$edge.length <- NULL
ml$node.label[ml$node.label == "Root"] <- ""
#full species names on both
ml$tip.label  <- state_df_iq$X.1[match(ml$tip.label,  state_df_iq$X)]
ast$tip.label <- state_df_iq$X.1[match(ast$tip.label, state_df_iq$X)]
setequal(ml$tip.label, ast$tip.label)   #TRUE = same 36 species
#face-to-face plot, rotated to minimise crossing lines
co <- cophylo(ml, ast, rotate = TRUE)
link_cols <- ifelse(grepl("veraevensoniae", co$assoc[, 1]), "red", "grey60")
pdf("ML_vs_wASTRAL.pdf", width = 11, height = 8)
plot(co, fsize = 0.5, link.type = "curved", link.lty = "solid", link.col = link_cols, link.lwd = 1)
nodelabels.cophylo(co$trees[[1]]$node.label, 1:co$trees[[1]]$Nnode + Ntip(co$trees[[1]]),
                   which = "left", frame = "none", cex = 0.35, adj = c(1.2, -0.5))
nodelabels.cophylo(co$trees[[2]]$node.label, 1:co$trees[[2]]$Nnode + Ntip(co$trees[[2]]),
                   which = "right", frame = "none", cex = 0.35, adj = c(-0.2, -0.5))
mtext("Concatenated ML (SH-aLRT/UFBoot)", side = 3, line = -1.5, adj = 0.05, cex = 0.8)
mtext("wASTRAL (quartet support q1)", side = 3, line = -1.5, adj = 0.95, cex = 0.8)
dev.off()
