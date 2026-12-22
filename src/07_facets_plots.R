#!/usr/bin/env Rscript
# Extra FACETS figures for the report, from the fine-pass (hisens) fit:
#   figures/facets_sv_boundaries.png  copy number on chr8, chr9, chr12 with the SV breakpoints that end on a boundary
#   figures/facets_clonality.png      cell fraction of every copy-number gain >= 1 Mb (clonal vs subclonal)
# Launched by src/07_facets_plots.sh (run from the project folder:  sbatch src/07_facets_plots.sh)
suppressPackageStartupMessages(library(ggplot2))

fit    <- readRDS("results/facets/AD2881__AD2882/AD2881__AD2882_hisens.rds")
segs   <- fit$segs
purity <- fit$purity

# ---- 1. Copy number around the SVs that land on copy-number boundaries ----
# window shown per chromosome (Mb) and the SV breakpoints from results/merged/somatic_SV_merged.tsv
win <- data.frame(chrom = c(8, 9, 12), from = c(20, 55, 0), to = c(90, 140, 40))
sv  <- data.frame(chrom = c(8, 12, 9),
                  pos   = c(49041532, 16754820, 65285735) / 1e6,
                  label = c("chr8-chr12 BND", "chr8-chr12 BND", "chr9 BND (Manta)"))

in_win <- function(d, x) { w <- win[match(d$chrom, win$chrom), ]; !is.na(w$from) & x >= w$from & x <= w$to }

snps <- fit$snps[fit$snps$chrom %in% win$chrom, c("chrom", "maploc", "cnlr")]
snps <- snps[seq(1, nrow(snps), by = 10), ]                 # every 10th SNP is enough to see the level
snps$mb <- snps$maploc / 1e6
snps <- snps[in_win(snps, snps$mb), ]

s <- segs[segs$chrom %in% win$chrom, ]
s$from <- pmax(s$start / 1e6, win$from[match(s$chrom, win$chrom)])
s$to   <- pmin(s$end / 1e6,   win$to[match(s$chrom, win$chrom)])
s <- s[s$to > s$from, ]

# two panels stacked: log-ratio (points + segment medians) and integer copy number
lr <- "copy-number log-ratio"; cn <- "integer copy number"
cn_long <- rbind(data.frame(chrom = s$chrom, from = s$from, to = s$to, y = s$tcn.em, allele = "total"),
                 data.frame(chrom = s$chrom, from = s$from, to = s$to, y = s$lcn.em, allele = "minor"))
cn_long$panel <- cn
lab <- function(x) paste0("chr", x)

p1 <- ggplot() +
  geom_point(data = transform(snps, panel = lr), aes(mb, cnlr), size = 0.1, alpha = 0.15, colour = "grey40") +
  geom_segment(data = transform(s, panel = lr), aes(x = from, xend = to, y = cnlr.median, yend = cnlr.median),
               colour = "red", size = 1) +
  geom_segment(data = cn_long, aes(x = from, xend = to, y = y, yend = y, colour = allele), size = 1.5) +
  geom_vline(data = sv, aes(xintercept = pos), linetype = "dashed", colour = "blue") +
  geom_text(data = transform(sv, panel = cn), aes(x = pos, y = 4.6, label = label),
            colour = "blue", size = 3, hjust = -0.05) +
  scale_colour_manual(values = c(total = "black", minor = "red")) +
  facet_grid(panel ~ chrom, scales = "free", labeller = labeller(chrom = lab)) +
  coord_cartesian(clip = "off") +
  labs(x = "position (Mb)", y = NULL, colour = "copy number",
       title = "Copy number around the SVs that land on copy-number boundaries",
       subtitle = sprintf("FACETS fine pass, purity %.2f, ploidy %.2f; blue dashed = SV breakpoint", purity, fit$ploidy)) +
  theme_bw() + theme(legend.position = "bottom")
ggsave("figures/facets_sv_boundaries.png", p1, width = 11, height = 6, dpi = 150)

# ---- 2. Clonality: cell fraction of each copy-number gain ----
g <- segs[segs$chrom < 23 & segs$tcn.em > 2 & !is.na(segs$lcn.em) & segs$end - segs$start >= 1e6, ]
g$region <- sprintf("chr%d:%.1f-%.1f Mb  (%d/%d)", g$chrom, g$start / 1e6, g$end / 1e6, g$tcn.em, g$lcn.em)
g$region <- factor(g$region, levels = rev(g$region))           # genome order, top to bottom
g$group  <- ifelse(g$cf.em >= purity - 0.02, "clonal (all tumor cells)", "subclonal")

p2 <- ggplot(g, aes(cf.em, region, colour = group)) +
  geom_vline(xintercept = purity, linetype = "dashed") +
  geom_point(aes(size = (end - start) / 1e6)) +
  scale_x_continuous(limits = c(0, 0.32),
                     sec.axis = sec_axis(~ . / purity, name = "share of tumor cells (cell fraction / purity)",
                                         labels = scales::percent)) +
  scale_colour_manual(values = c("clonal (all tumor cells)" = "firebrick", subclonal = "steelblue")) +
  labs(x = "cell fraction (share of all cells in the sample)", y = NULL, size = "length (Mb)", colour = NULL,
       title = "Copy-number gains: one clonal group and one subclonal group",
       subtitle = "segments >= 1 Mb, label = total/minor copies; dashed line = purity 0.30 (every tumor cell)") +
  theme_bw()
ggsave("figures/facets_clonality.png", p2, width = 9, height = 5, dpi = 150)

cat("wrote figures/facets_sv_boundaries.png, figures/facets_clonality.png\n")
