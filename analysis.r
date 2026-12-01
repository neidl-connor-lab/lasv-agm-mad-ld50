#!/usr/bin/env Rscript

## setup -----------------------------------------------------------------------
rm(list=ls(all.names=TRUE))
suppressPackageStartupMessages(library(tidyverse))
suppressPackageStartupMessages(library(ggsurvfit))
options(stringsAsFactors=FALSE)
theme_set(ggpubr::theme_pubr() + 
          theme(legend.position="right",
                legend.background=element_blank()))

# helper variables
cols.grp <- c("Succumbed"="#e41a1c",
              "Symptomatic"="black",
              "Asymptomatic"="darkgrey")
shpe.nhp <- c("Su-1"=3,
              "Su-2"=4,
              "Su-3"=8,
              "Su-4"=15,
              "Sym-1"=3,
              "Sym-2"=4,
              "Sym-3"=8,
              "Asym-1"=3,
              "Asym-2"=4,
              "Asym-3"=8,
              "Asym-4"=15,
              "Asym-5"=16)
cols.nhp <- c("Su-1"="#e41a1c",
              "Su-2"="#e41a1c",
              "Su-3"="#e41a1c",
              "Su-4"="#e41a1c",
              "Sym-1"="black",
              "Sym-2"="black",
              "Sym-3"="black",
              "Asym-1"="darkgrey",
              "Asym-2"="darkgrey",
              "Asym-3"="darkgrey",
              "Asym-4"="darkgrey",
              "Asym-5"="darkgrey")

# load the full Excel table 
sheets <- readxl::excel_sheets("data.xlsx")
df <- lapply(sheets, function(i) { readxl::read_excel("data.xlsx", sheet=i)})
names(df) <- sheets
rm(sheets)

# init figures
fig1 <- list()
fig4 <- list()
sup1 <- list()

## the basics: survival, scores, and clinical signs ----------------------------
# format outcome and group. order NHPs by day of death and then group
df$animals <- df$animals %>%
              mutate(Outcome=factor(Outcome),
                     Group=factor(Group, levels=names(cols.grp))) %>%
              arrange(Group, Death) %>%
              mutate(NHP=factor(NHP, levels=names(shpe.nhp)))

# mean and 95% CI TTD 
df$animals %>%
  filter(Outcome=="Succumbed") %>%
  select(Death) %>%
  unlist() %>%
  t.test()

# scores
# extract the challenge time and calculate time since challenge for all obs
baseline <- df$scores %>%
            group_by(NHP) %>%
            top_n(n=-1, wt=Datetime) %>%
            ungroup() %>%
            rename(Challenge=Datetime) %>%
            select(NHP, Challenge)
scores <- df$scores %>%
          # add in challenge dose
          left_join(df$animals, by="NHP") %>%
          # calculate time (days) since exact challenge time
          left_join(baseline, by="NHP") %>%
          mutate(DPI=as.integer(Datetime-Challenge),
                 DPI=DPI/(60*60*24),
                 NHP=factor(NHP, levels=levels(df$animals$NHP)))
fig1$A <- scores %>%
          mutate(Score=if_else(Score > 9, 9, Score)) %>% # cap score at >=9 
          ggplot(aes(DPI, Score)) +
          geom_hline(yintercept=9, col="lightgrey", linetype=3) +
          geom_line(aes(col=NHP, group=NHP), lineend="round") +
          geom_point(aes(shape=NHP, col=NHP)) +
          scale_shape_manual(NULL, values=shpe.nhp) +
          scale_color_manual(NULL, values=cols.nhp) +
          scale_x_continuous("Days postinfection", breaks=seq(0, 35, 7)) +
          scale_y_continuous("Clinical score", 
                             breaks=c("0"=0, "3"=3, "6"=6, "≥9"=9)) +
          labs(title="Clinical scores") +
          theme(legend.position="none")

# who scored at least once? only succumbed and symptomatic
scores %>%
  filter(Score > 0) %>%
  select(NHP, Group) %>%
  distinct() %>%
  arrange(Group)

# when does scoring start?
scorestart <- scores %>%
              filter(Score > 0) %>%
              group_by(Group, NHP) %>%
              top_n(n=-1, wt=DPI) %>%
              ungroup()
# range and median by outcome
scorestart %>%
  group_by(Group) %>%
  summarise(Min=min(DPI),
            Max=max(DPI),
            Median=median(DPI))
# mean and 95% CI
scorestart %>%
  filter(Group=="Succumbed") %>%
  select(DPI) %>%
  unlist() %>%
  t.test()
scorestart %>%
  filter(Group=="Symptomatic") %>%
  select(DPI) %>%
  unlist() %>%
  t.test()
# any difference between succumbed and symptomatic? No, mostly from high var.
scorestart %>%
  rstatix::wilcox_test(DPI ~ Outcome)
# clean up
rm(scores, scorestart)

# decreased appetite
appetite <- df$observations %>%
            select(NHP, DPI, `Biscuits eaten`) %>%
            left_join(df$animals, by="NHP") %>%
             # remove D0 since we don't count biscuits that day
            filter(DPI > 0)
# for baseline, take D1-D4 average since these NHPs had crazy variation
baseline <- appetite %>%
            filter(DPI %in% 1:4) %>%
            group_by(NHP) %>%
            summarise(Baseline=mean(`Biscuits eaten`),
                      .groups="drop")
# calculate appetite relative to baseline
appetite <- appetite %>%
            left_join(baseline, by="NHP") %>%
            mutate(Appetite=`Biscuits eaten`/Baseline) 
# max appetite capped at 1 for visualization purposes
appetite$Appetite[appetite$Appetite > 1] <- 1
# plot it -- need to shift DPI by -1 since we're counting biscuits from the 
# previous day
fig1$B <- appetite %>%
          mutate(DPI=DPI-1,
                 NHP=factor(NHP, levels=rev(levels(df$animals$NHP)))) %>%
          ggplot(aes(DPI, NHP)) +
          geom_tile(aes(fill=Appetite), col="black") +
          scale_fill_gradient(NULL, low="black", high="white", na.value="black",
                              breaks=c(0, 0.5, 1), 
                              labels=c("0%", "50%", "100%")) +
          scale_x_continuous("Days postinfection", breaks=seq(0, 35, 7), 
                             limits=c(NA, 35), expand=c(0,0)) +
          scale_y_discrete(NULL, expand=c(0,0)) +
          facet_wrap(~Group, ncol=1, scales="free_y") +
          labs(title="Appetite") +
          theme(legend.position=c(0.75, 0.9),
                legend.direction="horizontal")

# clean up
rm(appetite, baseline)

## update LD50 -----------------------------------------------------------------
# using published data on this model https://doi.org/10.1016/j.xcrm.2025.102263

# using back-titer dose
drc::drm(Succumbed/Total ~ Actual, weights=Total, data=df$LD50, 
         fct=drc::LL.2(names=c("Slope", "LD50")), 
         type="binomial") %>%
  drc::ED(c(10, 50, 90), interval="delta", display=FALSE) %>%
  round(digits=1)

## viremia ---------------------------------------------------------------------
# add challenge dose
viremia <- df$virology.blood %>%
           left_join(df$animals, by="NHP") %>%
           mutate(NHP=factor(NHP, levels=levels(df$animals$NHP))) %>%
           select(NHP, DPI, Outcome, `GEq/mL`, `PFU/mL`, Group) %>%
           arrange(Group)

# when was virus first detectable?
viremia %>%
  reshape2::melt(id.vars=c("NHP", "DPI", "Group", "Outcome")) %>%
  filter(value > 0) %>%
  group_by(NHP, variable) %>%
  top_n(n=-1, wt=DPI) %>%
  reshape2::dcast(NHP + Group + Outcome ~ variable, value.var="DPI") %>%
  arrange(Group, Outcome)

# qRT-PCR
fig1$C <- viremia %>%
          mutate(`GEq/mL`=if_else(`GEq/mL`==0, 99, `GEq/mL`)) %>% # add 1e2 LOD
          ggplot(aes(DPI, `GEq/mL`)) +
          geom_line(aes(col=NHP, group=NHP), lineend="round") +
          geom_point(aes(col=NHP, shape=NHP)) +
          scale_shape_manual(NULL, values=shpe.nhp) +
          scale_color_manual(NULL, values=cols.nhp) +
          scale_y_continuous("N GEq/mL", limits=c(99, 1e13), 
                             breaks=c(99, 1e4, 1e8, 1e12),
                             labels=c("<LoD", "1e+04", "1e+08", "1e+12"),
                             trans="log10") +
          scale_x_continuous("Days postinfection", breaks=seq(0, 35, 7)) +
          labs(title="LASV RNA") +
          theme(legend.position="none")

# plaque assay
fig1$D <- viremia %>%
          mutate(`PFU/mL`=if_else(`PFU/mL` < 25, 24, `PFU/mL`)) %>% # add 24 PFU LOD
          ggplot(aes(DPI, `PFU/mL`)) +
          geom_line(aes(col=NHP, group=NHP), lineend="round") +
          geom_point(aes(col=NHP, shape=NHP)) +
          scale_shape_manual(NULL, values=shpe.nhp) +
          scale_color_manual(NULL, values=cols.nhp) +
          scale_y_continuous("LASV PFU/mL", limits=c(24, 1e7), breaks=c(24, 1e3, 1e6),
                             labels=c("<LoD", "1e+03", "1e+06"), trans="log10") +
          scale_x_continuous("Days postinfection", breaks=seq(0, 35, 7)) +
          labs(title="LASV titer") +
          theme(legend.position="none")

# is there a difference in viral load at onset between symptomatic and succumbed
viremia %>%
  reshape2::melt(id.vars=c("NHP", "Outcome", "Group", "DPI"),
                 variable.name="Assay") %>%
  filter(value > 0,
         Group != "Asymptomatic") %>%
  group_by(NHP, Assay) %>%
  slice_min(n=1, order_by=DPI, with_ties=FALSE) %>%
  ungroup() %>%
  group_by(Assay) %>%
  rstatix::wilcox_test(value ~ Group)

# is there a difference in peak viral load?
# using all groups here since 0 is a valid value
viro.peaks <- viremia %>%
              select(-DPI) %>%
              reshape2::melt(id.vars=c("NHP", "Outcome", "Group"),
                             variable.name="Assay") %>%
              group_by(NHP, Assay) %>%
              slice_max(value, n=1, with_ties=FALSE) %>%
              ungroup() 
# check: what is min/max each group? Thresholding by outcome.
viro.peaks %>%
  group_by(Assay, Group) %>%
  summarise(Max=max(value),
            Min=min(value),
            .groups="drop")
# kw test first -- yes to both assays
viro.peaks %>%
  group_by(Assay) %>%
  rstatix::kruskal_test(value ~ Group)
# plot these with dunn post-hoc
fig1$E <- viro.peaks %>%
          filter(Assay=="GEq/mL") %>%
          mutate(value=if_else(value==0, 99, value)) %>% # add 1e2 LOD 
          ggplot(aes(Group, value)) +
          geom_hline(yintercept=5e10, linetype=3, col="grey", lineend="round") +
          geom_boxplot(fill="grey90", outliers=FALSE) +
          geom_jitter(aes(col=NHP, shape=NHP), height=0) +
          scale_shape_manual(NULL, values=shpe.nhp) +
          scale_color_manual(NULL, values=cols.nhp) +
          ggpubr::stat_pwc(method="dunn_test", label="p.adj.signif",
                           step.increase=0.2) +
          scale_y_continuous("N GEq/mL",  breaks=c(99, 1e4, 1e8, 1e12),
                             labels=c("<LoD", "1e+04", "1e+08", "1e+12"),
                             trans="log10", expand=expansion(c(0.05, 0.2))) +
          labs(x=NULL, title="Max RNA") +
          theme(axis.text.x=element_blank(),
                axis.ticks.x=element_blank(),
                legend.position="none")
fig1$F <- viro.peaks %>%
          filter(Assay=="PFU/mL") %>%
          mutate(value=if_else(value < 24, 24, value)) %>% # add 24 LOD to 0s
          ggplot(aes(Group, value)) +
          geom_hline(yintercept=1e3, linetype=3, col="grey", lineend="round") +
          geom_boxplot(fill="grey90", outliers=FALSE) +
          geom_jitter(aes(col=NHP, shape=NHP), height=0) +
          scale_shape_manual(NULL, values=shpe.nhp) +
          scale_color_manual(NULL, values=cols.nhp) +
          ggpubr::stat_pwc(method="dunn_test", label="p.adj.signif",
                           step.increase=0.2) +
          scale_y_continuous("LASV PFU/mL", breaks=c(24, 1e3, 1e6),
                             labels=c("<LoD", "1e+03", "1e+08"),
                             trans="log10", expand=expansion(c(0.05, 0.2))) +
          labs(x=NULL, title="Max titer") +
          theme(axis.text.x=element_blank(),
                axis.ticks.x=element_blank(),
                legend.position="none")

# clean up
rm(viremia, viro.peaks)

# tissue virology
sup1$B <- df$virology.tissues %>%
          mutate(`GEq/g`=if_else(`GEq/g`==0, 1e4, `GEq/g`)) %>% # add LOD
          filter(Tissue != "Aqueous humor") %>%
          left_join(df$animals, by="NHP") %>%
          ggplot(aes(Tissue, `GEq/g`)) +
          geom_boxplot(aes(fill=Group, col=Group), alpha=0.5, na.rm=TRUE,
                       outlier.size=0.5) +
          scale_fill_manual(NULL, values=cols.grp) +
          scale_color_manual(NULL, values=cols.grp) +
          scale_y_continuous("N GEq/g", breaks=c(1e4, 1e8, 1e12, 1e16),
                             labels=c("<LoD", "1e+08", "1e+12", "1e+16"),
                             trans="log10", expand=expansion(c(0.1, 0.2))) +
          labs(x=NULL, title="LASV RNA in tissues") +
          theme(axis.text.x=element_text(angle=60, hjust=1))

sup1$C <- df$virology.tissues %>%
          select(-`GEq/g`) %>%
          na.omit() %>%
          select(Tissue) %>%
          distinct() %>%
          left_join(df$virology.tissues, by=colnames(.)) %>%
          mutate(`PFU/g`=if_else(`PFU/g` < 250, 249, `PFU/g`)) %>% # add LOD
          filter(Tissue != "Aqueous humor") %>%
          left_join(df$animals, by="NHP") %>%
          ggplot(aes(Tissue, `PFU/g`)) +
          geom_boxplot(aes(fill=Group, col=Group), alpha=0.5, na.rm=TRUE,
                       outlier.size=0.5) +
          scale_fill_manual(NULL, values=cols.grp) +
          scale_color_manual(NULL, values=cols.grp) +
          scale_y_continuous("LASV PFU/g", breaks=c(249, 1e4, 1e6, 1e8),
                             labels=c("<LoD", "1e+04", "1e+06", "1e+08"),
                             trans="log10", expand=expansion(c(0.1, 0.2))) +
          labs(x=NULL, title="Infectious LASV in tissues") +
          theme(axis.text.x=element_text(angle=60, hjust=1))

## clinical pathology ----------------------------------------------------------
# format clinical chemistry
chem <- df$chemistry %>%
        left_join(select(df$animals, NHP, Outcome, Group, Death), 
                  by="NHP") %>%
        reshape2::melt(id.vars=c("NHP", "DPI", "Outcome", "Group", "Death"),
                       variable.name="Analyte",
                       value.name="Concentration") %>%
        mutate(NHP=factor(NHP, levels=rev(levels(df$animals$NHP))),
               Type="chem")
# format hematology
hema <- df$hematology %>%
        select(-starts_with("Mean"), -starts_with("Hem")) %>%
        left_join(select(df$animals, NHP, Outcome, Group, Death),
                  by="NHP") %>%
        reshape2::melt(id.vars=c("NHP", "DPI", "Outcome", "Group", "Death"),
                       variable.name="Analyte",
                       value.name="Concentration") %>%
        mutate(Type="hema")
# combine and format
clinpath <- rbind(chem, hema) %>%
            mutate(NHP=factor(NHP, levels=levels(df$animals$NHP)))
chem <- levels(chem$Analyte)
hema <- levels(hema$Analyte)
# date a "datetime" variable for terminals
clinpath$Datetime <- clinpath$DPI
clinpath$Datetime[(clinpath$DPI != 35) & (clinpath$DPI==clinpath$Death)] <- "Terminal"
clinpath$Datetime <- factor(clinpath$Datetime, levels=unique(clinpath$Datetime))

# when do we see changes per analyte in succumbing animals?
# not all animals have distinct D14/terminal, so using KW instead of Friedman
# also, we can use all baseline instead of just n=4
analytes <- clinpath %>%
            filter(Group=="Succumbed" | Datetime=="0") %>%
            mutate(Datetime=droplevels(Datetime)) %>%
            group_by(Analyte) %>%
            rstatix::kruskal_test(Concentration ~ Datetime) %>%
            filter(p < 0.05) 
# run Dunn post-hoc and filter for comparisons relative to D0/baseline
clinpath %>%
  filter(Group=="Succumbed" | Datetime=="0",
         Analyte %in% analytes$Analyte) %>%
  mutate(Datetime=droplevels(Datetime)) %>%
  group_by(Analyte) %>%
  rstatix::dunn_test(Concentration ~ Datetime) %>%
  select(Analyte, group1, group2, p.adj, p.adj.signif) %>%
  rstatix::p_format(new.col=TRUE, digits=1) %>%
  filter(group1==0,
         p.adj < 0.05)

# what about symptomatic animals?
# we could use friedman, but need to compare to succumbed AGMs -- 
# using KW to be consistent
analytes <- clinpath %>%
            filter(Group=="Symptomatic" | Datetime=="0") %>%
            mutate(Datetime=droplevels(Datetime)) %>%
            group_by(Analyte) %>%
            rstatix::kruskal_test(Concentration ~ Datetime) %>%
            filter(p < 0.05) 
# run Dunn post-hoc and filter for comparisons relative to D0/baseline
# ALB is nearly significant at D14 but we have only 6x samples (3:3)
clinpath %>%
  filter(Group=="Symptomatic" | Datetime=="0",
         Analyte %in% analytes$Analyte) %>%
  mutate(Datetime=droplevels(Datetime)) %>%
  group_by(Analyte) %>%
  rstatix::dunn_test(Concentration ~ Datetime) %>%
  select(Analyte, group1, group2, p.adj, p.adj.signif) %>%
  rstatix::p_format(new.col=TRUE, digits=1) %>%
  filter(group1==0,
         p.adj < 0.05)

# repeat for asymptomatic
analytes <- clinpath %>%
            filter(Group=="Asymptomatic" | Datetime=="0") %>%
            mutate(Datetime=droplevels(Datetime)) %>%
            group_by(Analyte) %>%
            rstatix::kruskal_test(Concentration ~ Datetime) %>%
            filter(p < 0.05) 
# run Dunn post-hoc and filter for comparisons relative to D0/baseline
# ALB is nearly significant at D14 but we have only 6x samples (3:3)
clinpath %>%
  filter(Group=="Asymptomatic" | Datetime=="0",
         Analyte %in% analytes$Analyte) %>%
  mutate(Datetime=droplevels(Datetime)) %>%
  group_by(Analyte) %>%
  rstatix::dunn_test(Concentration ~ Datetime) %>%
  select(Analyte, group1, group2, p.adj, p.adj.signif) %>%
  rstatix::p_format(new.col=TRUE, digits=1) %>%
  filter(group1==0,
         p.adj < 0.05)
rm(analytes)

# plot all spaghetti
spaghetti <- c(chem, hema) %>%
             lapply(function(i) {
               # plot it
               clinpath %>%
                 filter(Analyte==i,
                        !is.na(Concentration)) %>%
                 ggplot(aes(DPI, Concentration)) +
                 geom_line(aes(group=NHP, col=NHP), lineend="round") +
                 geom_point(aes(shape=NHP, col=NHP)) +
                 scale_shape_manual(NULL, values=shpe.nhp) +
                 scale_color_manual(NULL, values=cols.nhp) +
                 scale_x_continuous("DPI", breaks=seq(0, 35, 7)) +
                 labs(y=df$units$Units[df$units$Analyte==i], title=i) +
                 theme(legend.position="none")
            })
names(spaghetti) <- c(chem, hema)
# format legend
spaghetti$horizontal <- spaghetti$GLU +
                        guides(color=guide_legend(nrow=2),
                               shape=guide_legend(nrow=2)) +
                        theme(legend.position="bottom")
spaghetti$horizontal <- cowplot::get_legend(spaghetti$horizontal)

# plot all
x <- cowplot::plot_grid(plotlist=spaghetti[c(chem, hema)], 
                        labels="AUTO", ncol=4)
cowplot::plot_grid(x, spaghetti$horizontal, ncol=1, rel_heights=c(20, 1))
ggsave("analysis/supplemental2.pdf",
       units="in", width=7.5, height=9)
# plot selected spaghetti
fig4 <- spaghetti[c("ALB", "Platelets", "Neutrophils", "CRP", "AST")] %>%
        lapply(function(i) {
          i + scale_x_continuous("Days postinfection", breaks=seq(0, 35, 7))
        })
names(fig4) <- LETTERS[1:length(fig4)]
fig4$legend <- spaghetti$GLU +
               guides(color=guide_legend(ncol=2),
                      shape=guide_legend(ncol=2)) +
               theme(legend.position="right")
fig4$legend <- cowplot::get_legend(fig4$legend)
rm(x, spaghetti)

# calculate and compare baseline (pooled), max, and min
# baseline
comparison <- clinpath %>%
              filter(DPI<=0) %>%
              mutate(Comparison="D0")
# max
comparison <- clinpath %>%
              group_by(NHP, Analyte) %>%
              slice_max(order_by=Concentration, with_ties=FALSE) %>%
              mutate(Comparison="Max") %>% 
              rbind(comparison)
# min
comparison <- clinpath %>%
              group_by(NHP, Analyte) %>%
              slice_min(order_by=Concentration, with_ties=FALSE) %>%
              mutate(Comparison="Min") %>% 
              rbind(comparison) %>%
              ungroup() %>%
              mutate(Comparison=factor(Comparison, 
                                       levels=c("D0", "Min", "Max")),
                     # update group D0
                     Group=if_else(Comparison=="D0", "D0", Group),
                     Group=factor(Group, levels=c("D0", names(cols.grp))))

# insufficient samples (<8) for symptomatic vs. succumbed comparisons; 
# use thresholding
comparison %>%
  filter(Group!="Asymptomatic") %>%
  group_by(Analyte, Group, Comparison) %>%
  summarise(Max=max(Concentration),
            Min=min(Concentration),
            .groups="drop") %>%
  reshape2::melt(id.vars=c("Group", "Analyte", "Comparison"),
                 value.name="Concentration") %>%
  mutate(variable=interaction(Group, variable),
         Comparison=if_else(Comparison=="D0", 
                            str_remove(variable, "D0\\."),
                            Comparison)) %>%
  reshape2::dcast(Analyte + Comparison ~ variable, value.var="Concentration") %>%
  filter((Comparison=="Max" &
            (Succumbed.Min > Symptomatic.Max | 
             Symptomatic.Min > Succumbed.Max)) |
         (Comparison=="Min" & 
            (Succumbed.Max < Symptomatic.Min |
             Symptomatic.Max < Succumbed.Min)))

# comparison #1: max/min each group vs. pooled baseline (MWU/WX)
# assumptions check: only keep max/min groups with >1 value (not all <LOD)
comps.bl <- comparison %>%
            filter(Comparison != "D0") %>%
            select(Analyte, Comparison, Group, Concentration) %>%
            distinct() %>%
            group_by(Analyte, Comparison, Group) %>%
            summarise(Values=n(),
                      .groups="drop") %>%
            filter(Values > 1) %>%
            mutate(groups=interaction(Analyte, Comparison, Group)) %>%
            select(groups) %>%
            unlist() %>%
            as.character()
comps.bl <- comparison %>%
            mutate(groups=interaction(Analyte, Comparison, Group)) %>%
            filter(Comparison=="D0" | groups %in% comps.bl) %>%
            mutate(groups=interaction(Comparison, Group)) %>% 
            group_by(Analyte) %>%
            rstatix::wilcox_test(Concentration ~ groups, ref.group="D0.D0") %>%
            filter(p.adj < 0.05) %>%
            # add x positions
            mutate(xmin=1, # D0
                   # extract comparison and group
                   Comparison=factor(str_extract(group2, "^[^\\.]+"),
                                     levels=levels(comparison$Comparison)),
                   Group=factor(str_extract(group2, "[^\\.]+$"),
                                levels=names(cols.grp)),
                   # format xmax position
                   xmax=factor(Group, labels=c(-0.266667, 0, 0.266667)),
                   xmax=as.numeric(as.character(xmax)),
                   xmax=as.numeric(Comparison)+xmax) %>%
            # arrange by the rightmost x position
            arrange(xmax)

# comparison #2: inter-group comparison at max/min (KW -> dunn)
comps.grps <- comparison %>%
              filter(Group != "D0") %>%
              group_by(Analyte, Comparison) %>%
              rstatix::kruskal_test(Concentration ~ Group) %>%
              # keep only valid comparisons
              filter(p < 0.05) %>%
              select(Analyte, Comparison) %>%
              # add back data to run dunn
              left_join(comparison, by=c("Analyte", "Comparison")) %>%
              group_by(Analyte, Comparison) %>%
              rstatix::dunn_test(Concentration ~ Group) %>%
              filter(p.adj < 0.05) %>%
              # add x positions
              rstatix::add_xy_position(x="Comparison", step.increase=0)

# plot everything
comparison <- c(chem, hema) %>%
              lapply(function(i) {
                # subset comparisons and stats
                analyte <- filter(comparison, Analyte==i) # data
                bl <- filter(comps.bl, Analyte==i) # comparisons to baseline
                grp <- filter(comps.grps, Analyte==i) # comparisons within peaks
                
                # build the basic plot
                p <- analyte %>%
                     ggplot(aes(Comparison, Concentration)) +
                     geom_boxplot(aes(group=interaction(Group, Comparison)), 
                                  fill="grey90", col="black", 
                                  outliers=FALSE) +
                     geom_point(aes(group=interaction(Group, Comparison), 
                                    col=NHP, shape=NHP), size=0.5, 
                                position=position_jitterdodge(jitter.width=0.6)) +
                  scale_color_manual(NULL, values=cols.nhp) +
                  scale_shape_manual(NULL, values=shpe.nhp) + 
                  ggnewscale::new_scale_color() # in case of color by group
                
                # add comparisons to baseline, if any
                if(dim(bl)[1] > 0) {
                  # define increment and add y coordinates
                  increment <- 0.2*max(analyte$Concentration)
                  bl$y.position <- max(analyte$Concentration) + 
                                   increment*1:dim(bl)[1]  
                  # add to plot
                  p <- p +
                       ggpubr::stat_pvalue_manual(data=bl, color="Group", 
                                                  tip.length=0, show.legend=FALSE) +
                       scale_color_manual(NULL, values=cols.grp)
                }
                
                # add inter-group comparisons, if any
                if(dim(grp)[1] > 0) {
                  p <- p +
                       ggpubr::stat_pvalue_manual(data=grp, step.increase=0.2, 
                                                  step.group.by="Comparison", 
                                                  bracket.nudge.y=0.5*increment)
                }
                
                # finish building plot and return
                p +
                  scale_y_continuous(df$units$Units[df$units$Analyte==i],
                                     expand=expansion(mult=c(0.05, 0.1))) +
                  labs(x=NULL,
                       title=i) +
                  theme(legend.position="none")
              })
names(comparison) <- c(chem, hema)
# format legend
comparison$horizontal <- comparison$GLU +
                         theme(legend.position="bottom") +
                         guides(color=guide_legend(nrow=2),
                                shape=guide_legend(nrow=2, 
                                                   override.aes=list(size=1))) 
                         
comparison$horizontal <- cowplot::get_legend(comparison$horizontal)

# plot all
x <- cowplot::plot_grid(plotlist=comparison[c(chem, hema)], 
                        labels="AUTO", ncol=4)
cowplot::plot_grid(x, comparison$horizontal, ncol=1, rel_heights=c(10, 1))
ggsave("analysis/supplemental3.pdf", units="in", width=7.5, height=9)

# plot selected
comparison <- comparison[c("ALB", "Platelets", "Neutrophils", "CRP", "AST")]
names(comparison) <- LETTERS[6:10]
fig4 <- c(fig4, comparison)
rm(x, comparison)

# clean up
rm(comps.bl, comps.grps, chem, hema, clinpath)

## ELISAs ----------------------------------------------------------------------
# over time
df$ELISAs %>%
  select(-IgM) %>%
  left_join(df$animals, by="NHP") %>%
  mutate(NHP=factor(NHP, levels=levels(df$animals$NHP)),
         IgG=if_else(IgG < 50, 49, IgG)) %>%
  ggplot(aes(DPI, IgG)) +
  geom_line(aes(group=NHP, col=NHP)) +
  geom_point(aes(col=NHP, shape=NHP)) +
  scale_shape_manual(NULL, values=shpe.nhp) +
  scale_color_manual(NULL, values=cols.nhp) +
  scale_x_continuous("Days postinfection", breaks=seq(0, 35, 7)) +
  scale_y_continuous("IgG", breaks=c(49, 200, 800, 3200, 12800),
                     labels=c("<LOD", 200, 800, 3200, 12800), trans="log2") +
  facet_wrap(~Antigen)

# is there any difference between groups at peak titers?
elisas <- df$ELISAs %>%
          select(-IgM) %>%
          group_by(NHP, Antigen) %>%
          slice_max(n=1, order_by=IgG, with_ties=FALSE) %>%
          ungroup() %>%
          left_join(df$animals, by="NHP")

# get p-value significance by testing by KW
elisas %>%
  mutate(IgG=log2(IgG+1)) %>%
  group_by(Antigen) %>%
  rstatix::kruskal_test(IgG ~ Group) %>%
  filter(p < 0.05)

# plot it and add statistical comparisons
fig1$G <- elisas %>%
          mutate(IgG=if_else(IgG < 50, 49, IgG)) %>% # add LOD
          ggplot(aes(Group, IgG)) +
          geom_boxplot(aes(group=Group), fill="grey90", outliers=FALSE) +
          geom_jitter(aes(group=Group, col=NHP, shape=NHP), height=0) +
          scale_color_manual(NULL, values=cols.nhp) +
          scale_shape_manual(NULL, values=shpe.nhp) +
          ggpubr::stat_pwc(method="dunn_test", p.adjust.by="panel", 
                           label="p.adj.signif", step.increase=0.2) +
          scale_y_continuous("Endpoint titer", breaks=c(49, 200, 800, 3200, 12800),
                             labels=c("<LOD", 200, 800, 3200, 12800),
                             trans="log2", expand=expansion(c(0.05, 0.2))) +
          facet_wrap(~Antigen) +
          labs(x=NULL, title="IgG ELISAs") +
          theme(legend.position="none",
                axis.text.x=element_blank(),
                axis.ticks.x=element_blank())

# clean up
rm(elisas)

## PRNTs -----------------------------------------------------------------------
# get the average plaques per sample
prnt <- df$PRNTs %>%
        reshape2::melt(measure.vars=c("Plaques A", "Plaques B"),
                       value.name="Plaques") %>%
        group_by(NHP, DPI, Batch, `Dilution factor`) %>%
        summarise(Plaques=mean(Plaques),
                  .groups="drop")
# pull out VC and calculate the baseline for each batch
vc <- prnt %>%
      filter(NHP=="VC") %>%
      rename(VC=Plaques) %>%
      select(Batch, VC)
# calculate % reduction
prnt <- prnt %>%
        filter(NHP != "VC") %>%
        # add in VC counts and calculate % reduction
        left_join(vc, by="Batch") %>%
        # add NHP info
        left_join(df$animals, by="NHP") %>%
        # calculate % reduction
        mutate(Reduction=VC-Plaques,
               PercentReduction=100*Reduction/VC,
               NHP=factor(NHP, levels=levels(df$animals$NHP)))
# update the DPI to factor (0, 14, "terminal", 35)
prnt$DPI[(prnt$Outcome=="Succumbed") & (prnt$DPI==prnt$Death)] <- "Terminal"
prnt$DPI <- factor(prnt$DPI, levels=c("0", "14", "Terminal", "35"))

# bound the % reduction to [0, 100]
prnt$PercentReduction[prnt$PercentReduction < 0] <- 0

# plot each NHP by group
sup1$A <- prnt %>%
          arrange(desc(DPI)) %>%
          ggplot(aes(`Dilution factor`, PercentReduction)) +
          geom_hline(yintercept=50, linetype=3, col="lightgrey") +
          geom_line(aes(group=interaction(NHP, DPI), col=DPI)) +
          geom_point(aes(col=DPI, shape=NHP), size=2) +
          scale_shape_manual(values=shpe.nhp) +
          scale_color_brewer(palette="Paired") +
          scale_x_continuous(breaks=c(10, 40, 160, 640, 2560), trans="log2") +
          scale_y_continuous("Neutralization (%)", limits=c(0, 100)) +
          facet_wrap(~Group, nrow=1) +
          labs(title="PRNT curves") +
          guides(shape=guide_legend(ncol=2)) +
          theme(legend.box="horizontal",
                axis.text.x=element_text(angle=45, hjust=0.8))

# plot neutralization for each at the lowest dilution and compare outcomes
prnt <- prnt %>%
        filter(`Dilution factor`==10,
               DPI %in% c("Terminal", "35")) %>%
        group_by(NHP) %>%
        slice_max(order_by=PercentReduction, n=1, with_ties=FALSE) %>%
        ungroup()
# all groups by KW to check for significance
rstatix::kruskal_test(prnt, PercentReduction ~ Group)
fig1$H <- prnt %>%
          ggplot(aes(Group, PercentReduction)) +
          geom_hline(yintercept=50, linetype=3, col="lightgrey") +
          geom_boxplot(outliers=FALSE, col="black", fill="grey90") +
          geom_jitter(aes(col=NHP, shape=NHP), height=0) +
          scale_shape_manual(NULL, values=shpe.nhp) +
          scale_color_manual(NULL, values=cols.nhp) +
          scale_y_continuous("Neutralization (%)", breaks=c(0, 25, 50, 75, 100),
                             expand=expansion(mult=c(0.1, 0.2))) +
          ggpubr::stat_pwc(method="dunn_test", label="p.adj.signif", 
                           step.increase=0.2) +
          labs(x=NULL, title="LASV neutralization") +
          guides(shape=guide_legend(ncol=2)) +
          theme(axis.text.x=element_blank(),
                axis.ticks.x=element_blank())

# clean up
rm(prnt, vc)

## build figures ---------------------------------------------------------------
# figure 1
r1 <- cowplot::plot_grid(fig1$A, fig1$C, nrow=1, labels=c("A", "C"))
r2 <- cowplot::plot_grid(fig1$E, fig1$F, nrow=1, labels=c("E", "F"))
r2 <- cowplot::plot_grid(fig1$D, r2, ncol=1, labels="D")
r2 <- cowplot::plot_grid(fig1$B, r2, nrow=1, labels="B")
r3 <- cowplot::plot_grid(fig1$G, fig1$H, nrow=1, labels=c("G", "H"))
cowplot::plot_grid(r1, r2, r3, ncol=1, rel_heights=c(1, 2, 1))
ggsave("analysis/figure1.pdf", units="in", width=7.5, height=9)
rm(r1, r2, r3, fig1)

# figure 4
r1 <- cowplot::plot_grid(plotlist=fig4[LETTERS[1:4]], labels=LETTERS[1:4])
r2 <- cowplot::plot_grid(plotlist=fig4[LETTERS[5:7]], nrow=1, labels=LETTERS[5:7],
                         rel_widths=c(2, 1, 1))
r3 <- cowplot::plot_grid(fig4$H, fig4$I, fig4$J, fig4$legend, nrow=1, 
                         labels=LETTERS[8:10])
cowplot::plot_grid(r1, r2, r3, ncol=1, rel_heights=c(2, 1, 1))
ggsave("analysis/figure4.pdf", units="in", width=7.5, height=8)
rm(r1, r2, r3, fig4)

# supplemental 1
cowplot::plot_grid(plotlist=sup1[LETTERS[1:3]], labels=LETTERS[1:3], ncol=1,
                   rel_heights=c(2, 3, 3))
ggsave("analysis/supplemental1.pdf", units="in", width=7.5, height=9)
rm(sup1)

## fin -------------------------------------------------------------------------
sessionInfo()
