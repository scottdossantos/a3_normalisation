# scale models of vaginal metatranscriptome data: health vs. BV

# Scott Dos Santos
# Last edited: 2026-12-17

################################# description #################################

# applying different normalisations to sequencing data during differential
# abundance or expression analysis can change the results drastically when there
# are differences in scale between the groups in question. This script shows how
# both ALDEx2 and ALDEx3 can be used to account for this using informed scale
# models

#################################### setup ####################################

library(dplyr)
library(ggplot2)
library(ALDEx3)
library(patchwork)

# load count data from gh
url.counts <- "https://github.com/scottdossantos/dossantos2024study/raw/refs/heads/main/Rdata/ko.both.Rda"
tf.counts <- tempfile(fileext = ".Rda")
download.file(url = url.counts, destfile = tf.counts, mode = "wb")
load(tf.counts)
unlink(tf.counts)

# load metadata from gh
url.meta <- "https://github.com/scottdossantos/dossantos2024study/raw/refs/heads/main/Rdata/hm.metadata.Rda"
tf.meta <- tempfile(fileext = ".Rda")
download.file(url = url.meta, destfile = tf.meta, mode = "wb")
load(tf.meta)
unlink(tf.meta)

# load KEGG ko -> pathway table from gh
url.func <- "https://github.com/scottdossantos/dossantos2024study/raw/refs/heads/main/Rdata/ko.both.path.Rda"
tf.func <- tempfile(fileext = ".Rda")
download.file(url = url.func, destfile = tf.func, mode = "wb")
load(tf.func)
unlink(tf.func)

# load df containing significantly different KO terms between H/BV from original
# analysis (taken from 'lon_eur_health_vs_bv.R' in original study's repo)
# load count data from gh
url.a2.sig <- "https://github.com/scottdossantos/a3_normalisation/raw/refs/heads/main/data/mts.a2.clr.sig.Rda"
tf.a2.sig <- tempfile(fileext = ".Rda")
download.file(url = url.a2.sig, destfile = tf.a2.sig, mode = "wb")
load(tf.a2.sig)
unlink(tf.a2.sig)

# clean up vectors for loading
rm(list = c(ls(pattern = "tf"), ls(pattern = "url")))

# remove two samples from the filtered london/europe feature table aggregated by
# K0 number (classed as BV but almost no BV organisms):
#   -  v.001A: close to 100% L. gasseri with practically no BV organisms
#   -  v.019A: around 80 % iners, ~ 20% crispatus and a tiny bit of Gardnerella
ko.both<-ko.both[,-c(9,22)]

# remove non-bacterial KOs from the K number-aggregated, filtered feature table
# (these were discovered during curation of 'Unknown' pathways)
#    - K03364: Eukaryotic cell division cycle 20-like protein 1
#    - K13963: Serpin B (eukaryotic serine protease inhibitor)
#    - K01173: Mitochondrial endonuclease G
#    - K12373: Human lysosomal hexosaminidase
#    - K14327: Eukaryotic regulator of nonsense transcripts 2
#    - K00863: Human triose/dihydroxyacetone kinase
#    - K00599: Eukaryotic tRNA N(3)-methylcytidine methyltransferase
#    - K13993: Human HSP20
#    - K00811: Chloroplastic aspartate aminotransferase
#    - K03260: Eukaryotic translation initiation factor 4G
#    - K00985: Enterovirus RNA-directed RNA polymerase

ko.both <- ko.both[-which(grepl(paste("K03364","K13963","K01173","K12373",
                                      "K14327","K00863","K00599","K13993",
                                      "K00811","K03260","K00985", sep = "|"),
                                rownames(ko.both))),]

# this leaves 1649 KO terms across 42 samples

# load the aldex2 object containing the full scale model used in the published 
# analysis of vaginal metatranscriptome data (Dos Santos et al 2024. Microbiome
# https://doi.org/10.1186/s40168-024-01992-w )
# NOTE: this object can be generated from scratch by running the code following
#       the loading command, and is identical to 'ko.both.clr.all.Rda' in the
#       dossantos2024study repo

url.a2.clr <- "https://github.com/scottdossantos/a3_normalisation/raw/refs/heads/main/data/mts.a2.clr.all.Rda"
tf.a2.clr <- tempfile(fileext = ".Rda")
download.file(url = url.a2.clr, destfile = tf.a2.clr, mode = "wb")
load(tf.a2.clr)
unlink(tf.a2.clr)

# library(ALDEx2)
# mts.a2.conds <- c(rep('H',8), rep('B',12), rep('B',14), rep('H', 8))
# 
# set.seed(2023)
# mu.matrix <- aldex.makeScaleMatrix(gamma = 0.5, mu = c(1.15,1),
#                                    conditions = mts.a2.conds)
# 
# mts.a2.clr <- aldex.clr(reads = ko.both, conds = mts.a2.conds, mc.samples = 128, 
#                         denom = "all", gamma = mu.matrix, verbose = TRUE)
# 
# mts.a2.clr.e <- aldex.effect(mts.a2.clr, verbose = TRUE,
#                               include.sample.summary = TRUE)
# 
# mts.a2.clr.t <- aldex.ttest(mts.a2.clr, verbose = TRUE)
# 
# mts.a2.clr.all <- cbind(mts.a2.clr.e, mts.a2.clr.t)
# 
# save(mts.a2.clr.all, file = "~/Documents/GitHub/a3_normalisation/data/mts.a2.clr.all.Rda")

# rename metadata object
ko.both.meta <- hm.metadata[,c(1,2,4)]
rm(hm.metadata)

#################################### ALDEx2 ####################################

# get vectors of housekeeping functions (as in original publication: ribosome,
# aminoacyl-tRNA synthesis, glycolysis)
hk.all <- c(which(ko.both.path$pathway == "Ribosome"),
            which(ko.both.path$pathway == "Aminoacyl-tRNA biosynthesis"),
            which(ko.both.path$pathway == "Glycolysis / Gluconeogenesis"))

# get vector of genes which are significantly different between groups
sig.a2 <- which(mts.a2.clr.all$we.eBH <0.05)

# column in aldex2 results to colour points by
mts.a2.clr.all$group <- "ns"
mts.a2.clr.all$group[hk.all] <- "Housekeeping"
mts.a2.clr.all$group[sig.a2] <- "Signif."

# strip title
mts.a2.clr.all$strip <- "ALDEx2: CLR (\u03bc = 15 %, \u03b3 = 0.5)"

# set group to factor with desired order
mts.a2.clr.all$group <- factor(mts.a2.clr.all$group, levels = c("Housekeeping", "Signif.", "ns"))

# separate non-sig features and other features
mts.a2.clr.all.ns <- mts.a2.clr.all %>% 
  filter(group == "ns")

mts.a2.clr.all.oth <- mts.a2.clr.all %>% 
  filter(group != "ns")

# make dummy row to be covered up with white point
dummy.a2 <- data.frame(diff.win = 2.5, diff.btw = -5, group = "ns")


# colour vector
cols.sig.a2 <- c("gold2","red3", rgb(0,0,0,0.2))

# effect plot for aldex2 full scale model of health vs. BV KO terms
# png("~/Documents/GitHub/a3_normalisation/figs/mts.a2.clr.mw.png", 
#     units = "in", height = 4, width = 5, res = 600)

a2.clr.mw <- ggplot(data = mts.a2.clr.all.ns, aes(x = diff.win, y = diff.btw))+
  geom_abline(intercept = 0, slope = c(1,-1), linetype = 2, linewidth = 0.4, colour = "grey40")+
  geom_hline(yintercept = 0, linetype = 2, linewidth = 0.4, colour = "blue")+
  geom_point(colour = rgb(0,0,0,0.2), shape = 19, size = 1, show.legend = F)+
  geom_point(data = mts.a2.clr.all.oth, aes(fill = group), shape = 21, 
             colour = "black", stroke = 0.2, size = 1.55)+
  geom_point(data = dummy.a2, aes(fill = group), colour = rgb(0,0,0,0.2), size = 1)+
  geom_point(data = dummy.a2, shape = 19, colour = "white", size = 1)+
  annotate(geom = "text", x = 1.5, y = 6, colour = "grey40", size = 5, label = "Health", hjust = 0)+
  annotate(geom = "text", x = 1.5, y = -7.5, colour = "grey40", size = 5, label = "BV", hjust = 0)+
  scale_fill_manual(name = "KO term", values = cols.sig.a2)+
  xlab("Log dispersion within groups")+
  ylab("Log difference between groups")+
  facet_wrap(~strip)+
  theme_bw()+
  theme(panel.grid = element_blank(), legend.position = "top", 
        strip.text = element_text(face = "bold"), 
        legend.title = element_text(face = "bold"),
        legend.box.spacing = unit(0.01, "cm"))

a2.clr.mw

# dev.off()

################################# ALDEx3: CLR #################################

# make an aldex3 model of the data using CLR transformation, with gamma = 0.5
set.seed(2026)
mts.a3.clr <- aldex(Y = ko.both, X = ~`BV status`, data = ko.both.meta,
                    method = "lm", nsample = 256, n.cores = 8, 
                    scale = clr.sm, gamma = 0.5, p.adjust.method = "BH")

mts.a3.clr.sum <- summary(mts.a3.clr)

# check for significant features
length(which(mts.a3.clr.sum$p.val.adj <0.05)) # 1047

# calculate diff.win for effect plot (diff.win = std.error * sqrt(no. samples))
mts.a3.clr.sum$diff.win <- mts.a3.clr.sum$std.error * (sqrt(ncol(ko.both)))

# column in aldex2 results to colour points by
mts.a3.clr.sum$group <- "ns"
mts.a3.clr.sum$group[hk.all] <- "Housekeeping"
mts.a3.clr.sum$group[sig.a2] <- "Signif."

# strip title
mts.a3.clr.sum$strip <- "ALDEx3: CLR (\u03b3 = 0.5)"

# set group to factor with desired order
mts.a3.clr.sum$group <- factor(mts.a3.clr.sum$group, levels = c("Housekeeping", "Signif.", "ns"))

# separate non-sig features and other features
mts.a3.clr.sum.ns <- mts.a3.clr.sum %>% 
  filter(group == "ns")

mts.a3.clr.sum.oth <- mts.a3.clr.sum %>% 
  filter(group != "ns")

# make dummy row to be covered up with white point
dummy.a3.clr <- data.frame(diff.win = 2.5, estimate = -5, group = "ns")

# effect plot for aldex3 CLR model of health vs. BV KO terms
# effect plot for aldex3 CLR model of health vs. BV KO terms
# png("~/Documents/GitHub/a3_normalisation/figs/mts.a3.clr.mw.png", 
#     units = "in", height = 4, width = 5, res = 600)

a3.clr.mw <- ggplot(data = mts.a3.clr.sum.ns, aes(x = diff.win, y = estimate))+
  geom_abline(intercept = 0, slope = c(1,-1), linetype = 2, linewidth = 0.4, colour = "grey40")+
  geom_hline(yintercept = 0, linetype = 2, linewidth = 0.4, colour = "blue")+
  geom_point(colour = rgb(0,0,0,0.2), shape = 19, size = 1, show.legend = F)+
  geom_point(data = mts.a3.clr.sum.oth, aes(fill = group), shape = 21, 
             colour = "black", stroke = 0.2, size = 1.55)+
  geom_point(data = dummy.a3.clr, aes(fill = group), colour = rgb(0,0,0,0.2), size = 1)+
  geom_point(data = dummy.a3.clr, shape =19, colour = "white", size = 2)+
  annotate(geom = "text", x = 2.7, y = 8.5, colour = "grey40", size = 5, label = "Health", hjust = 0)+
  annotate(geom = "text", x = 2.7, y = -6, colour = "grey40", size = 5, label = "BV", hjust = 0)+
  scale_fill_manual(name = "KO term", values = cols.sig.a2)+
  xlab("Log dispersion within groups")+
  ylab("Log difference between groups")+
  facet_wrap(~strip)+
  theme_bw()+
  theme(panel.grid = element_blank(), legend.position = "top", 
        strip.text = element_text(face = "bold"), 
        legend.title = element_text(face = "bold"),
        legend.box.spacing = unit(0.01, "cm"))

a3.clr.mw

# dev.off()

################################# ALDEx3: TSS #################################

# make an aldex3 model of the data using TSS transformation, with gamma = 0.5
set.seed(2026)
mts.a3.tss <- aldex(Y = ko.both, X = ~`BV status`, data = ko.both.meta,
                    method = "lm", nsample = 256, n.cores = 8, 
                    scale = tss.sm, gamma = 0.5, p.adjust.method = "BH")

mts.a3.tss.sum <- summary(mts.a3.tss)

# check for significant features
length(which(mts.a3.tss.sum$p.val.adj <0.05)) # 845

# calculate diff.win for effect plot (diff.win = std.error * sqrt(no. samples))
mts.a3.tss.sum$diff.win <- mts.a3.tss.sum$std.error * (sqrt(ncol(ko.both)))

# column in aldex2 results to colour points by
mts.a3.tss.sum$group <- "ns"
mts.a3.tss.sum$group[hk.all] <- "Housekeeping"
mts.a3.tss.sum$group[sig.a2] <- "Signif."

# strip title
mts.a3.tss.sum$strip <- "ALDEx3: TSS (\u03b3 = 0.5)"

# set group to factor with desired order
mts.a3.tss.sum$group <- factor(mts.a3.tss.sum$group, levels = c("Housekeeping", "Signif.", "ns"))

# separate non-sig features and other features
mts.a3.tss.sum.ns <- mts.a3.tss.sum %>% 
  filter(group == "ns")

mts.a3.tss.sum.oth <- mts.a3.tss.sum %>% 
  filter(group != "ns")

# make dummy row to be covered up with white point
dummy.a3.tss <- data.frame(diff.win = 2.5, estimate = -5, group = "ns")

# effect plot for aldex3 tss model of health vs. BV KO terms
png("~/Documents/GitHub/a3_normalisation/figs/mts.a3.tss.mw.png",
    units = "in", height = 4, width = 5, res = 600)

a3.tss.mw <- ggplot(data = mts.a3.tss.sum.ns, aes(x = diff.win, y = estimate))+
  geom_abline(intercept = 0, slope = c(1,-1), linetype = 2, linewidth = 0.4, colour = "grey40")+
  geom_hline(yintercept = 0, linetype = 2, linewidth = 0.4, colour = "blue")+
  geom_point(colour = rgb(0,0,0,0.2), shape = 19, size = 1, show.legend = F)+
  geom_point(data = mts.a3.tss.sum.oth, aes(fill = group), shape = 21, 
             colour = "black", stroke = 0.2, size = 1.55)+
  geom_point(data = dummy.a3.tss, aes(fill = group), colour = rgb(0,0,0,0.2), size = 1)+
  geom_point(data = dummy.a3.tss, shape =19, colour = "white", size = 2)+
  annotate(geom = "text", x = 1.3, y = 5.55, colour = "grey40", size = 5, label = "Health", hjust = 0)+
  annotate(geom = "text", x = 1.3, y = -8.05, colour = "grey40", size = 5, label = "BV", hjust = 0)+
  scale_fill_manual(name = "KO term", values = cols.sig.a2)+
  xlab("Log dispersion within groups")+
  ylab("Log difference between groups")+
  facet_wrap(~strip)+
  theme_bw()+
  theme(panel.grid = element_blank(), legend.position = "top", 
        strip.text = element_text(face = "bold"), 
        legend.title = element_text(face = "bold"),
        legend.box.spacing = unit(0.01, "cm"))

a3.tss.mw

dev.off()

# subset aldex3 for only significant KOs and add functional lookup
mts.a3.tss.sum.sig <- mts.a3.tss.sum[which(mts.a3.tss.sum$p.val.adj <0.05),]
mts.a3.tss.sum.sig$path <- ko.both.path[mts.a3.tss.sum.sig$entity,1]

# how many of the original KO terms are present in the TSS aldex3 model
length(intersect(rownames(mts.a2.clr.sig), mts.a3.tss.sum.sig$entity)) / nrow(mts.a3.tss.sum.sig) *100

# 96.3 % of all findings replicated in TSS model

############################# ALDEx3: HK abundance #############################

# TSS is able to replicate the ALDEx2 result without needing a full scale model
# to centre the housekeeping functions properly. This is due to the fact that
# the HK functions are incredibly abundant in terms of RELATIVE abundance, which 
# is what TSS is dealing with. The relative abundance of housekeeping functions
# is high, regardless of the group (by definition, they are ubiquitous), and the
# changes between the groups are minimal. Make a Bland-Altman (MA) plot to show
# this

# make dummy row to be covered up with white point
dummy.a2 <- data.frame(rab.all = -5, diff.btw = 5, group = "ns")

# make an MA plot from ALDEx2 data
# png("~/Documents/GitHub/a3_normalisation/figs/mts.a2.clr.ma.png",
#     units = "in", height = 4, width = 5, res = 600)

a2.clr.ma <- ggplot(data = mts.a2.clr.all.ns, aes(x = rab.all, y = diff.btw))+
  geom_hline(yintercept = 0, linetype = 2, linewidth = 0.4, colour = "blue")+
  geom_point(colour = rgb(0,0,0,0.2), shape = 19, size = 1, show.legend = F)+
  geom_point(data = mts.a2.clr.all.oth, aes(fill = group), shape = 21, 
             colour = "black", stroke = 0.2, size = 1.55)+
  geom_point(data = dummy.a2, aes(fill = group), colour = rgb(0,0,0,0.2), size = 1)+
  geom_point(data = dummy.a2, shape = 19, colour = "white", size = 1)+
  annotate(geom = "text", x = -2.5, y = 4.5, colour = "grey40", size = 5, label = "Health", hjust = 1)+
  annotate(geom = "text", x = -2.5, y = -4.75, colour = "grey40", size = 5, label = "BV", hjust = 1)+
  scale_fill_manual(name = "KO term", values = cols.sig.a2)+
  xlab("Log abundance")+
  ylab("Log difference between groups")+
  facet_wrap(~strip)+
  theme_bw()+
  theme(panel.grid = element_blank(), legend.position = "top", 
        strip.text = element_text(face = "bold"), 
        legend.title = element_text(face = "bold"),
        legend.box.spacing = unit(0.01, "cm"))

a2.clr.ma

# dev.off()

# almost all housekeeping genes on right hand side of plot


# load function for extracting scaled log-ratio data
source("~/Documents/PostDoc_Western/Protocols_and_Scripts/R/aldex.medianScaledData.R")

# extract scaled data from aldex TSS object
mts.a3.tss.scaled <- aldex.medianScaledData(a3.output = mts.a3.tss)

# calculate rab.all for features (median of each feature across all samples)
mts.a3.tss.sum$rab.all <- apply(mts.a3.tss.scaled, 1, median)

# re-split data frame into ns and sig/hk
mts.a3.tss.sum.ns <- mts.a3.tss.sum %>% 
  filter(group == "ns")

mts.a3.tss.sum.oth <- mts.a3.tss.sum %>% 
  filter(group != "ns")

# make dummy row to be covered up with white point
dummy.a3.tss <- data.frame(rab.all = -5, estimate = 5, group = "ns")

# make an MA plot from ALDEx3 TSS data
# png("~/Documents/GitHub/a3_normalisation/figs/mts.a3.tss.ma.png",
#     units = "in", height = 4, width = 5, res = 600)

a3.tss.ma <- ggplot(data = mts.a3.tss.sum.ns, aes(x = rab.all, y = estimate))+
  geom_hline(yintercept = 0, linetype = 2, linewidth = 0.4, colour = "blue")+
  geom_point(colour = rgb(0,0,0,0.2), shape = 19, size = 1, show.legend = F)+
  geom_point(data = mts.a3.tss.sum.oth, aes(fill = group), shape = 21, 
             colour = "black", stroke = 0.2, size = 1.55)+
  geom_point(data = dummy.a3.tss, aes(fill = group), colour = rgb(0,0,0,0.2), size = 1)+
  geom_point(data = dummy.a3.tss, shape = 19, colour = "white", size = 1)+
  annotate(geom = "text", x = -4, y = 4.05, colour = "grey40", size = 5, label = "Health", hjust = 1)+
  annotate(geom = "text", x = -4, y = -4.3, colour = "grey40", size = 5, label = "BV", hjust = 1)+
  scale_fill_manual(name = "KO term", values = cols.sig.a2)+
  xlab("Log abundance")+
  ylab("Log difference between groups")+
  facet_wrap(~strip)+
  theme_bw()+
  theme(panel.grid = element_blank(), legend.position = "top", 
        strip.text = element_text(face = "bold"), 
        legend.title = element_text(face = "bold"),
        legend.box.spacing = unit(0.01, "cm"))

a3.tss.ma

# dev.off()



########################## final figure: MW/MA plots ##########################

# edit aldex2 clr mw plot
dummy.a2 <- data.frame(diff.win = 2.5, diff.btw = -5, group = "ns")

plot.tl <- ggplot(data = mts.a2.clr.all.ns, aes(x = diff.win, y = diff.btw))+
  geom_abline(intercept = 0, slope = c(1,-1), linetype = 2, linewidth = 0.4, colour = "grey40")+
  geom_hline(yintercept = 0, linetype = 2, linewidth = 0.4, colour = "blue")+
  geom_point(colour = rgb(0,0,0,0.2), shape = 19, size = 0.5, show.legend = F)+
  geom_point(data = mts.a2.clr.all.oth, aes(fill = group), shape = 21, 
             colour = "black", stroke = 0.2, size = 1.2, show.legend = F)+
  geom_point(data = dummy.a2, aes(fill = group), colour = rgb(0,0,0,0.2), size = 1, show.legend = F)+
  geom_point(data = dummy.a2, shape = 19, colour = "white", size = 1, show.legend = F)+
  annotate(geom = "text", x = 0.5, y = 7.5, colour = "grey40", size = 5, label = "H", hjust = 0)+
  annotate(geom = "text", x = 0.5, y = -7.5, colour = "grey40", size = 5, label = "BV", hjust = 0)+
  scale_y_continuous(limits = c(-11, 11), expand = c(0,0))+
  scale_x_continuous(limits = c(0, 13.5), expand = c(0,0))+
  scale_fill_manual(name = "KO term", values = cols.sig.a2)+
  xlab("Log dispersion within groups")+
  ylab("Log difference between groups")+
  facet_wrap(~strip)+
  theme_bw()+
  theme(panel.grid = element_blank(), legend.position = "top", 
        strip.text = element_text(face = "bold"), 
        legend.title = element_text(face = "bold"),
        legend.box.spacing = unit(0.01, "cm"))


# edit aldex3 clr mw plot
dummy.a3.clr <- data.frame(diff.win = 2.5, estimate = -5, group = "ns")

plot.c <- ggplot(data = mts.a3.clr.sum.ns, aes(x = diff.win, y = estimate))+
  geom_abline(intercept = 0, slope = c(1,-1), linetype = 2, linewidth = 0.4, colour = "grey40")+
  geom_hline(yintercept = 0, linetype = 2, linewidth = 0.4, colour = "blue")+
  geom_point(colour = rgb(0,0,0,0.2), shape = 19, size = 0.5, show.legend = F)+
  geom_point(data = mts.a3.clr.sum.oth, aes(fill = group), shape = 21, 
             colour = "black", stroke = 0.2, size = 1.2, show.legend = F)+
  geom_point(data = dummy.a3.clr, aes(fill = group), colour = rgb(0,0,0,0.2), size = 1, show.legend = F)+
  geom_point(data = dummy.a3.clr, shape =19, colour = "white", size = 2, show.legend = F)+
  annotate(geom = "text", x = 0.5, y = 7.5, colour = "grey40", size = 5, label = "H", hjust = 0)+
  annotate(geom = "text", x = 0.5, y = -7.5, colour = "grey40", size = 5, label = "BV", hjust = 0)+
  scale_fill_manual(name = "KO term", values = cols.sig.a2)+
  scale_y_continuous(limits = c(-11, 11), expand = c(0,0))+
  scale_x_continuous(limits = c(0, 13.5), expand = c(0,0))+
  xlab("Log dispersion within groups")+
  ylab("")+
  facet_wrap(~strip)+
  theme_bw()+
  theme(panel.grid = element_blank(), legend.position = "top", 
        strip.text = element_text(face = "bold"), 
        legend.title = element_text(face = "bold"),
        legend.box.spacing = unit(0.01, "cm"))


# edit aldex3 tss mw plot
dummy.a3.tss <- data.frame(diff.win = 2.5, estimate = -5, group = "ns")

plot.tr <- ggplot(data = mts.a3.tss.sum.ns, aes(x = diff.win, y = estimate))+
  geom_abline(intercept = 0, slope = c(1,-1), linetype = 2, linewidth = 0.4, colour = "grey40")+
  geom_hline(yintercept = 0, linetype = 2, linewidth = 0.4, colour = "blue")+
  geom_point(colour = rgb(0,0,0,0.2), shape = 19, size = 0.5, show.legend = F)+
  geom_point(data = mts.a3.tss.sum.oth, aes(fill = group), shape = 21, 
             colour = "black", stroke = 0.2, size = 1.2, show.legend = F)+
  geom_point(data = dummy.a3.tss, aes(fill = group), colour = rgb(0,0,0,0.2), size = 1, show.legend = F)+
  geom_point(data = dummy.a3.tss, shape =19, colour = "white", size = 2, show.legend = F)+
  annotate(geom = "text", x = 0.5, y = 7.5, colour = "grey40", size = 5, label = "H", hjust = 0)+
  annotate(geom = "text", x = 0.5, y = -7.5, colour = "grey40", size = 5, label = "BV", hjust = 0)+
  scale_fill_manual(name = "KO term", values = cols.sig.a2)+
  scale_y_continuous(limits = c(-11, 11), expand = c(0,0))+
  scale_x_continuous(limits = c(0, 13.5), expand = c(0,0))+
  xlab("Log dispersion within groups")+
  ylab("")+
  facet_wrap(~strip)+
  theme_bw()+
  theme(panel.grid = element_blank(), legend.position = "top", 
        strip.text = element_text(face = "bold"), 
        legend.title = element_text(face = "bold"),
        legend.box.spacing = unit(0.01, "cm"))


# edit aldex2 clr ma plot
dummy.a2 <- data.frame(rab.all = -5, diff.btw = 5, group = "ns")

plot.bl <- ggplot(data = mts.a2.clr.all.ns, aes(x = rab.all, y = diff.btw))+
  geom_hline(yintercept = 0, linetype = 2, linewidth = 0.4, colour = "blue")+
  geom_point(colour = rgb(0,0,0,0.2), shape = 19, size = 0.5, show.legend = F)+
  geom_point(data = mts.a2.clr.all.oth, aes(fill = group), shape = 21, 
             colour = "black", stroke = 0.2, size = 1.2, show.legend = F)+
  geom_point(data = dummy.a2, aes(fill = group), colour = rgb(0,0,0,0.2), size = 1, show.legend = F)+
  geom_point(data = dummy.a2, shape = 19, colour = "white", size = 1, show.legend = F)+
  annotate(geom = "text", x = -23.5, y = 4.5, colour = "grey40", size = 5, label = "H", hjust = 0)+
  annotate(geom = "text", x = -23.5, y = -4.75, colour = "grey40", size = 5, label = "BV", hjust = 0)+
  scale_fill_manual(name = "KO term", values = cols.sig.a2)+
  scale_y_continuous(limits = c(-10.5, 9.5), expand = c(0,0))+
  scale_x_continuous(limits = c(-24, -2.5), expand = c(0,0))+
  xlab("Log abundance")+
  ylab("Log difference between groups")+
  facet_wrap(~strip)+
  theme_bw()+
  theme(panel.grid = element_blank(), legend.position = "top", 
        strip.text = element_text(face = "bold"), 
        legend.title = element_text(face = "bold"),
        legend.box.spacing = unit(0.01, "cm"))


# edit aldex3 tss ma plot
dummy.a3.tss <- data.frame(rab.all = -5, estimate = 5, group = "ns")

plot.br <- ggplot(data = mts.a3.tss.sum.ns, aes(x = rab.all, y = estimate))+
  geom_hline(yintercept = 0, linetype = 2, linewidth = 0.4, colour = "blue")+
  geom_point(colour = rgb(0,0,0,0.2), shape = 19, size = 0.5, show.legend = F)+
  geom_point(data = mts.a3.tss.sum.oth, aes(fill = group), shape = 21, 
             colour = "black", stroke = 0.2, size = 1.2, show.legend = F)+
  geom_point(data = dummy.a3.tss, aes(fill = group), colour = rgb(0,0,0,0.2), size = 1, show.legend = F)+
  geom_point(data = dummy.a3.tss, shape = 19, colour = "white", size = 1, show.legend = F)+
  annotate(geom = "text", x = -3, y = 4.05, colour = "grey40", size = 5, label = "H", hjust = 1)+
  annotate(geom = "text", x = -3, y = -4.3, colour = "grey40", size = 5, label = "BV", hjust = 1)+
  scale_fill_manual(name = "KO term", values = cols.sig.a2)+
  scale_y_continuous(limits = c(-10.5, 9.5), expand = c(0,0))+
  scale_x_continuous(limits = c(-24, -2.5), expand = c(0,0))+
  xlab("Log abundance")+
  ylab("")+
  facet_wrap(~strip)+
  theme_bw()+
  theme(panel.grid = element_blank(), legend.position = "top", 
        strip.text = element_text(face = "bold"), 
        legend.title = element_text(face = "bold"),
        legend.box.spacing = unit(0.01, "cm"))


# plot final figure
# png("~/Documents/GitHub/a3_normalisation/figs/mts.MW-MA.plots.png",
#     units = "in", height = 5, width = 8, res = 600)

(plot.tl | plot.c | plot.tr) / (plot.bl | plot.br)

# dev.off()

# above png to be edited in inkscape to add a legend centred at the top
