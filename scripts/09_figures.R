suppressMessages(library(tidyverse))
suppressMessages(library(latex2exp))
suppressMessages(library(cowplot))
suppressMessages(library(patchwork))
suppressMessages(library(ggrepel))
suppressMessages(library(Seurat))
suppressMessages(library(grid))
suppressMessages(library(RColorBrewer))
suppressWarnings(library(CellChat))
suppressWarnings(library(gridGraphics))
suppressWarnings(library(scales))

#Create folders for images
dir.create('scripts/images/publication_figures', recursive = TRUE)

#Set figure save path for all figures
figure_path = 'scripts/images/publication_figures/'

#================Figure 1================
cytokine_data = read.csv('cytokine_pooled_data.csv')
merged_data = readRDS('integrated_merged_data.RDS')
WT_stim_response = read.csv('WT_stim_response_DEG.csv')

IL8 = cytokine_data[cytokine_data$Analyte == 'IL8' , ]
IL8_ctrl = cytokine_data[cytokine_data$Analyte == 'IL8' & cytokine_data$Condition == 'Control', 'Concentration']
IL8_stim = cytokine_data[cytokine_data$Analyte == 'IL8' & cytokine_data$Condition == 'GBS', 'Concentration']

IL1B = cytokine_data[cytokine_data$Analyte == 'IL1B' , ]
IL1B_ctrl = cytokine_data[cytokine_data$Analyte == 'IL1B' & cytokine_data$Condition == 'Control', 'Concentration']
IL1B_stim = cytokine_data[cytokine_data$Analyte == 'IL1B' & cytokine_data$Condition == 'GBS', 'Concentration']

TNFa = cytokine_data[cytokine_data$Analyte == 'TNFa' , ]
TNFa_ctrl = cytokine_data[cytokine_data$Analyte == 'TNFa' & cytokine_data$Condition == 'Control', 'Concentration']
TNFa_stim = cytokine_data[cytokine_data$Analyte == 'TNFa' & cytokine_data$Condition == 'GBS', 'Concentration']

il8_pval = t.test(IL8_ctrl, IL8_stim, paired = TRUE)$p.value
il1b_pval = t.test(IL1B_ctrl, IL1B_stim,  paired = TRUE)$p.value
tnfa_pval = t.test(TNFa_ctrl, TNFa_stim, paired = TRUE)$p.value

pval_to_stars = function(pval){
  significance = 'N.S.'
  if (pval < 0.0001){
    significance = '****'
  } else if (pval < 0.001){
    significance = '***'
  } else if(pval < 0.01){
    significance = '**'
  } else if(pval < 0.05){
    significance = '*'
  }
  return(significance)
}

bar_colors = c('#00BFC4', '#F8766D')

il8_plot = ggplot(IL8, aes(x = Analyte, y = Concentration, fill = Condition)) +
  stat_summary(fun=mean, geom="bar", position = position_dodge(0.7), width = 0.3, color = 'black') +
  stat_summary(fun.data = mean_se, geom = "errorbar", width = 0.1, position = position_dodge(0.7)) +
  geom_point(position = position_jitterdodge(dodge.width = 0.7, jitter.width = 0.1), size = 4, show.legend = FALSE) + 
  annotate(geom = 'segment', x = 0.83, xend = 1.17, y = 6500, yend = 6500) +
  annotate(geom = 'segment', x = 0.83, xend = 0.83, y = 6300, yend = 6500) +
  annotate(geom = 'segment', x = 1.17, y = 6300, yend = 6500) +
  annotate(geom = 'text', x = 1, y = 6600, label = pval_to_stars(il8_pval), size = 12) +
  coord_cartesian(ylim = c(0, 8000)) +
  scale_y_continuous(expand = c(0, 0)) +
  scale_x_discrete(labels = c('')) +
  labs(x = '', y = 'Concentration (pg/mL)', fill = '') +
  ggtitle(label = 'IL-8') +
  scale_fill_manual(labels = c('Control', 'Stimulated'), values = bar_colors)+
  guides(fill = guide_legend(keywidth = unit(1, "cm"), keyheight = unit(1, "cm"))) +
  theme_classic() +
  theme(legend.position = 'none', axis.title.y = element_text(size = 18),
        axis.ticks.x = element_blank(),
        axis.text = element_text(size = 16), legend.title = element_text(size = 18),
        legend.text = element_text(size = 16),
        panel.background = element_rect(fill = "transparent", colour = NA),
        plot.background = element_rect(fill = "transparent", colour = NA),
        plot.title = element_text(hjust = 0.5, size = 24),
        legend.background = element_rect(fill = "transparent"),
        plot.margin = margin(t = 5.5, r = 5.5, b = 0, l = 5.5, unit = "pt"))

il1b_plot = ggplot(IL1B, aes(x = Analyte, y = Concentration, fill = Condition)) +
  stat_summary(fun=mean, geom="bar", position = position_dodge(0.7), width = 0.3, color = 'black') +
  stat_summary(fun.data = mean_se, geom = "errorbar", width = 0.1, position = position_dodge(0.7)) +
  geom_point(position = position_jitterdodge(dodge.width = 0.7, jitter.width = 0.1), size = 4, show.legend = FALSE) + 
  annotate(geom = 'segment', x = 0.83, xend = 1.17, y = 1550, yend = 1550) +
  annotate(geom = 'segment', x = 0.83, xend = 0.83, y = 1500, yend = 1550) +
  annotate(geom = 'segment', x = 1.17, y = 1500, yend = 1550) +
  annotate(geom = 'text', x = 1, y = 1550, label = pval_to_stars(il1b_pval), size = 12) +
  coord_cartesian(ylim = c(0, 2000)) +
  scale_y_continuous(expand = c(0, 0)) +
  scale_x_discrete(labels = c('')) +
  labs(x = '', y = '', fill = '') +
  ggtitle(label = TeX('IL-1$\\beta$')) +
  scale_fill_manual(labels = c('Control', 'Stimulated'), values = bar_colors)+
  guides(fill = guide_legend(keywidth = unit(1, "cm"), keyheight = unit(1, "cm"))) +
  theme_classic() +
  theme(legend.position = 'none', axis.title.y = element_text(size = 18),
        axis.ticks.x = element_blank(),
        axis.text = element_text(size = 16), legend.title = element_text(size = 18),
        legend.text = element_text(size = 16),
        panel.background = element_rect(fill = "transparent", colour = NA),
        plot.background = element_rect(fill = "transparent", colour = NA),
        plot.title = element_text(hjust = 0.5, size = 24),
        legend.background = element_rect(fill = "transparent"),
        plot.margin = margin(t = 5.5, r = 5.5, b = 0, l = 5.5, unit = "pt"))

tnfa_plot = ggplot(TNFa, aes(x = Analyte, y = Concentration, fill = Condition)) +
  stat_summary(fun=mean, geom="bar", position = position_dodge(0.7), width = 0.3, color = 'black') +
  stat_summary(fun.data = mean_se, geom = "errorbar", width = 0.1, position = position_dodge(0.7)) +
  geom_point(position = position_jitterdodge(dodge.width = 0.7, jitter.width = 0.1), size = 4, show.legend = FALSE) + 
  annotate(geom = 'segment', x = 0.83, xend = 1.17, y = 875, yend = 875) +
  annotate(geom = 'segment', x = 0.83, xend = 0.83, y = 850, yend = 875) +
  annotate(geom = 'segment', x = 1.17, y = 850, yend = 875) +
  annotate(geom = 'text', x = 1, y = 875, label = pval_to_stars(tnfa_pval), size = 12) +
  coord_cartesian(ylim = c(0, 1000)) +
  scale_y_continuous(expand = c(0, 0)) +
  scale_x_discrete(labels = c('')) +
  labs(x = '', y = '', fill = '') +
  ggtitle(label = 'TNF') +
  scale_fill_manual(labels = c('Control', 'Stimulated'), values = bar_colors)+
  guides(fill = guide_legend(keywidth = unit(1, "cm"), keyheight = unit(1, "cm"))) +
  theme_classic() +
  theme(legend.position = 'none', axis.title.y = element_text(size = 18),
        axis.ticks.x = element_blank(),
        axis.text = element_text(size = 16), legend.title = element_text(size = 18),
        legend.text = element_text(size = 16),
        panel.background = element_rect(fill = "transparent", colour = NA),
        plot.background = element_rect(fill = "transparent", colour = NA),
        plot.title = element_text(hjust = 0.5, size = 24),
        legend.background = element_rect(fill = "transparent"),
        plot.margin = margin(t = 5.5, r = 5.5, b = 0, l = 5.5, unit = "pt"))

legend = tnfa_plot + theme(legend.position = 'bottom')
legend = cowplot::get_plot_component(legend, pattern = 'guide-box-bottom',
                                     return_all = FALSE)
merged_data$cond = factor(merged_data$cond, levels = c('ctrl', 'stim'))

#Create UMAP plot of data
umap_plot = DimPlot(merged_data, reduction = 'integrated_umap', group.by = 'cond',
                    raster = FALSE, order = c('ctrl', 'stim')) + 
  xlab('UMAP 1') + 
  ylab('UMAP 2') + 
  ggtitle('') + 
  coord_fixed() +
  xlim(-8.5, 8.5) + 
  ylim(-8.5, 8.5) & 
  theme(legend.position = 'none', legend.justification = 'center',
        legend.text = element_text(size = 16),
        axis.title = element_text(size = 16),
        axis.text = element_blank(),
        axis.ticks = element_blank(),
        panel.background = element_rect(fill = "transparent", colour = NA),
        plot.background = element_rect(fill = "transparent", colour = NA),
        legend.background = element_rect(fill = "transparent"),
        plot.margin = margin(t = 5.5, r = 5.5, b = 0, l = 5.5, unit = "pt"))

umap_plot_split = DimPlot(merged_data, reduction = 'integrated_umap', split.by = 'cond',
                          group.by = 'cond', raster = FALSE, cols = bar_colors) + 
  xlab('UMAP 1') + 
  ylab('UMAP 2') + 
  ggtitle('') + 
  coord_cartesian() +
  xlim(-8.5, 8.5) + 
  ylim(-8.5, 8.5) & 
  theme(legend.position = 'none', legend.justification = 'center',
        legend.text = element_text(size = 16),
        axis.title = element_text(size = 16),
        axis.text = element_blank(),
        axis.ticks = element_blank(),
        strip.text.x = element_blank(),
        panel.background = element_rect(fill = "transparent", colour = NA),
        plot.background = element_rect(fill = "transparent", colour = NA),
        legend.background = element_rect(fill = "transparent"),
        aspect.ratio = NULL)

options(ggrepel.max.overlaps = 10)

colors = c('Overexpressed' = 'red', 'Underexpressed' = 'deepskyblue', NS = 'lightgray')
sizes = c('Overexpressed' = 2, 'Underexpressed' = 2, 'NS' = 1)
alphas = c('Overexpressed' = 0.5, 'Underexpressed' = 0.5, 'NS' = 0.25)

#Volcano plot
volcano_plot = ggplot(WT_stim_response, aes(logFC, -log10(PValue), fill = DEG, alpha = DEG, size = DEG)) + 
  geom_hline(yintercept = -log10(1e-3), size = 0.25, linetype = 'dashed') + geom_vline(xintercept = c(-1, 1), size = 0.25, linetype = 'dashed') + 
  geom_point(shape = 21, color = 'black') + 
  theme_classic() + 
  geom_text_repel(aes(label = ifelse(PValue <= 1e-3 & abs(logFC) >= 1, gene, ""), segment.size = 0.25), color = 'black', alpha = 1, force = 2, nudge_y = 1, size = 4) +
  xlab(expression(log[2](FC))) + 
  ylab(expression(-log[10](p-value[adj.]))) +
  theme(plot.title = element_text(hjust = 0.5), legend.position = 'bottom',
        legend.text = element_text(size = 16),
        axis.title = element_text(size = 16),
        axis.text = element_text(size = 16),
        panel.background = element_rect(fill = "transparent", colour = NA),
        plot.background = element_rect(fill = "transparent", colour = NA),
        legend.background = element_rect(fill = "transparent")) + 
  xlim(-7, 7) +
  scale_y_continuous(expand = c(0, 0), limits = c(0, 40)) +
  scale_x_continuous(limits = c(-7, 7), breaks = seq(-7, 7)) +
  labs(fill = '') +
  guides(fill = guide_legend(override.aes = list(size = 7))) +
  scale_fill_manual(values = colors, breaks = c('Overexpressed', 'Underexpressed')) + 
  scale_alpha_manual(values = alphas, guide = 'none') + 
  scale_size_manual(values = sizes, guide = 'none')

#Pie chart of number of under/over-expressed genes
WT_stim_response_underexpressed = dim(WT_stim_response[WT_stim_response$DEG == 'Underexpressed', ])[1]
WT_stim_response_overexpressed = dim(WT_stim_response[WT_stim_response$DEG == 'Overexpressed', ])[1]

WT_stim_response_proportions = data.frame(group = c('Underexpressed', 'Overexpressed'),
                                          value = c(WT_stim_response_underexpressed, WT_stim_response_overexpressed))

WT_stim_response_proportions = WT_stim_response_proportions %>% arrange(desc(group)) %>% 
  mutate(prop = value/sum(WT_stim_response_proportions$value)*100) %>% 
  mutate(ypos = cumsum(prop) - 0.5*prop)

pie_chart = ggplot(WT_stim_response_proportions, aes(x = '', y = prop, fill = group)) + 
  geom_bar(stat = 'identity', width = 1, color = 'black') + 
  coord_polar('y', start = 0) + theme_void() + 
  geom_text(aes(y = ypos, label = format(value, nsmall = 1, big.mark = ',')), color = 'white', size = 8) + 
  scale_fill_manual(values = c('red', 'deepskyblue')) +
  ggtitle('') +
  labs(fill = '') +
  theme(legend.position = 'none')

volcano_plot_inset = volcano_plot + 
  inset_element(pie_chart, left = 0.03, right = 0.3, top = 0.6, bottom = 0.225, 
                align_to = 'full')

left_aligned = cowplot::align_plots(il8_plot, umap_plot_split,
                                    align = 'v', axis = 'l')

row1 = plot_grid(ggdraw(left_aligned[[1]]), ggdraw(il1b_plot), ggdraw(tnfa_plot), ggdraw(umap_plot),
                 nrow = 1, rel_widths = c(2/3, 2/3, 2/3, 1),
                 labels = c('A', '', '', 'B'), label_size = 28,
                 hjust = 0, label_x = -0.0015, align = 'h', axis = 'b')
row2 = plot_grid(left_aligned[[2]], volcano_plot_inset,
                 nrow = 1, rel_widths = c(1, 2),
                 labels = c('C', 'D'), label_size = 28,
                 hjust = 0, label_x = -0.0015, align = 'h', axis = 'b')

aligned_rows = cowplot::align_plots(row1, row2, align = 'v', axis = 'l')

figure_plot = plot_grid(row1, legend, row2,
                        ncol = 1, align = 'none', rel_heights = c(1, 0.1, 1))

save_plot('figure_1.png', figure_plot, ncol = 3, nrow = 2, base_height = 6, dpi = 600,
          base_width = 5.2, path = figure_path)

rm(list = setdiff(ls(), 'figure_path'))
gc()

#================Figure 3================
merged_data = readRDS('integrated_merged_data.rds')
stim_cells = readRDS('activated_stim_cells.rds')

gene_signature_umap = FeaturePlot(merged_data, features = 'proinflammatory_gene_signature1', 
                                  reduction = 'integrated_umap') +
  scale_colour_gradientn(colours = rev(brewer.pal(n = 11, name = 'RdBu')), limits = c(-2, 2), breaks = c(-2, 0, 2)) +
  coord_fixed(xlim = c(-8.5, 8.5), ylim = c(-8.5, 8.5), clip = 'off') + ggtitle('') +
  guides(color = guide_colorbar(label.position = 'top', frame.colour = 'black')) +
  annotation_custom(grob = textGrob(label = '-2', gp = gpar(col = 'black', fontsize = 18)),
                    xmin = -3, xmax = -3, ymin = -11.9, ymax = -11.9) +
  annotation_custom(grob = textGrob(label = '2', gp = gpar(col = 'black', fontsize = 18)),
                    xmin = 2.8, xmax = 2.8, ymin = -11.9, ymax = -11.9) +
  xlab('UMAP 1') + xlim(-8.5, 8.5) +
  ylab('UMAP 2') + ylim(-8.5, 8.5) &
  theme(legend.position = 'bottom', legend.justification = 'center',
        legend.text = element_blank(),
        axis.title = element_text(size = 18),
        axis.text = element_blank(),
        axis.ticks = element_blank(),
        panel.background = element_rect(fill = 'transparent', colour = NA),
        plot.background = element_rect(fill = 'transparent', colour = NA),
        legend.background = element_rect(fill = 'transparent'))

asc_umap = DimPlot(stim_cells, group.by = 'cluster', reduction = 'stimulated_UMAP', raster = FALSE, size = 3) + xlab('UMAP 1') + ylab('UMAP 2') + ggtitle('') + 
  lims(x = c(-3, 3), y = c(-3, 3)) +
  guides(color = guide_legend(override.aes = list(size = 7))) +
  coord_fixed() & 
  theme(legend.position = 'bottom', legend.justification = 'center',
        legend.text = element_text(size = 18),
        axis.title = element_text(size = 18),
        axis.text = element_blank(),
        axis.ticks = element_blank(),
        panel.background = element_rect(fill = 'transparent', colour = NA),
        plot.background = element_rect(fill = 'transparent', colour = NA),
        legend.background = element_rect(fill = 'transparent'))

asc_gene_signature_map = FeaturePlot(stim_cells, features = 'proinflammatory_gene_signature1', 
                                     reduction = 'stimulated_UMAP') +
  scale_colour_gradientn(colours = brewer.pal(n = 9, name = 'Reds'), limits = c(0, 2.5)) +
  coord_fixed(xlim = c(-3, 3), ylim = c(-3, 3), clip = 'off') + ggtitle('') +
  guides(color = guide_colorbar(label.position = 'top', frame.colour = 'black')) +
  annotation_custom(grob = textGrob(label = '0', gp = gpar(col = 'black', fontsize = 18)),
                    xmin = -0.95, xmax = -0.95, ymin = -4.18, ymax = -4.18) +
  annotation_custom(grob = textGrob(label = '2.5', gp = gpar(col = 'black', fontsize = 18)),
                    xmin = 1.1, xmax = 1.1, ymin = -4.18, ymax = -4.18) +
  xlab('UMAP 1')+
  ylab('UMAP 2')&
  theme(legend.position = 'bottom', legend.justification = 'center',
        legend.text = element_blank(),
        axis.title = element_text(size = 18),
        axis.text = element_blank(),
        axis.ticks = element_blank(),
        panel.background = element_rect(fill = 'transparent', colour = NA),
        plot.background = element_rect(fill = 'transparent', colour = NA),
        legend.background = element_rect(fill = 'transparent'))

figure_plot = plot_grid(gene_signature_umap, asc_umap, asc_gene_signature_map,
                        nrow = 1, align = 'h',
                        labels = c('A', 'B', 'C'), label_size = 28)
save_plot('figure_3.png', figure_plot, ncol = 3, nrow = 1,
          base_height = 6, base_width = 6, path = figure_path)

rm(list = setdiff(ls(), 'figure_path'))
gc()

#================Figure 4================
acronyms = c('ATP', 'MITF', 'SRP', 'GTPases', 'M', 'S', 'GPCR', 'HDMS',
             'PIP2', 'TNFR1', 'TNF', 'GTSE', 'G1', 'G2', 'NGF', 'NTRKS',
             'HSF1', 'DNA', 'IFN', 'ISG15')

replacement_patterns = setNames(acronyms, paste0('(?i)\\b', acronyms, '\\b'))

plot_names = c('ASC1', 'ASC2', 'ASC3', 'ASC4', 'ASC5')

colors = c('Positive' = 'red', 'Negative' = 'deepskyblue')

for(i in 1:length(plot_names)){
  gsea_results = read.csv(paste0('asc_', i, '_gsea_results.csv'))
  gsea_results = gsea_results[gsea_results$padj < 0.05, ] %>% drop_na()
  data = rbind(head(gsea_results, 5), tail(gsea_results, 5))
  data$enrichment = ifelse(data$NES > 0, 'Positive', 'Negative')
  data$title = data$pathway %>% 
    str_remove('^REACTOME_') %>% 
    str_replace_all('_', ' ') %>%
    str_to_sentence()
  data = data %>% mutate(title = str_replace_all(title, replacement_patterns))
  
  p = ggplot(data, aes(x = reorder(title, NES), y = NES)) +
    geom_point(aes(fill = enrichment, size = size), shape = 21) + 
    scale_fill_manual(values = colors) + 
    scale_size_area(max_size = 15, breaks = c(25, 50, 100, 200, 400), limits = c(0, 450)) +
    geom_hline(yintercept = 0) + 
    coord_flip() + 
    labs(x = '', y = 'NES', title = paste0('ASC', i)) +
    scale_x_discrete(labels = function(x) stringr::str_wrap(x, width = 45)) +
    ylim(c(-max(abs(data$NES)) - 0.5, max(abs(data$NES)) + 0.5)) + 
    theme_bw() + 
    theme(plot.title = element_text(hjust = 0.5, size = 24),
          legend.position = 'none', 
          axis.text = element_text(color = 'black', size = 16),
          axis.title = element_text(size = 18))
  
  assign(plot_names[i], p)
}

legend = ASC5 + theme(legend.position = 'bottom', 
                      legend.box = 'horizontal', 
                      legend.direction = 'horizontal',
                      legend.box.just = 'center',
                      legend.title = element_text(size = 18),
                      legend.text = element_text(size = 16)
) +
  labs(fill = 'Enrichment', size = 'Size') +
  guides(fill = guide_legend(order = 1, nrow = 1,
                             override.aes = list(size = 7)),
         size = guide_legend(order = 2, nrow = 1)
  )
legend = cowplot::get_plot_component(legend, pattern = 'guide-box-bottom',
                                     return_all = FALSE)

aligned_plots = cowplot::align_plots(ASC1, ASC2, ASC3, ASC4, ASC5,
                                     align = 'v', axis = 'lr')

row1 = plot_grid(NULL, aligned_plots[[1]], aligned_plots[[2]], NULL, align = 'h', labels = c('', 'A', 'B', ''),
                 label_size = 28, nrow = 1, rel_widths = c(0.5, 1, 1, 0.5))
row2 = plot_grid(aligned_plots[[3]], aligned_plots[[4]], aligned_plots[[5]], align = 'h', labels = c('C', 'D', 'E'),
                 label_size = 28, nrow = 1, rel_widths = c(1, 1, 1))

figure_no_legend = plot_grid(row1, row2, nrow = 2, rel_heights = c(1, 1))

figure = plot_grid(figure_no_legend, legend, ncol = 1,
                   rel_heights = c(1, 0.1))
save_plot('figure_4.png', figure, ncol = 3, nrow = 3,
          base_height = 4, base_width = 9,
          path = figure_path)

rm(list = setdiff(ls(), 'figure_path'))
gc()

#================Figure 5================
cellChat = readRDS('cellChat.rds')

make_chord_panel <- function(
    object,
    signaling,
    title,
    title_size = 24,
    title_face = "bold",
    panel_scale = 1.1
) {
  chord_grob <- cowplot::as_grob(function() {
    old_par <- graphics::par(
      mfrow = c(1, 1),
      xpd = NA
    )
    on.exit(graphics::par(old_par), add = TRUE)
    
    circlize::circos.clear()
    on.exit(circlize::circos.clear(), add = TRUE)
    
    CellChat::netVisual_chord_cell(
      object = object,
      signaling = signaling,
      title.name = "",
      show.legend = FALSE,
      color.use = hue_pal()(5),
      lab.cex = 1.2
    )
  })
  
  cowplot::ggdraw(clip = "on") +
    cowplot::draw_grob(
      chord_grob,
      x = 0,
      y = 0,
      width = 1,
      height = 0.90,
      scale = panel_scale,
      clip = "on"
    ) +
    cowplot::draw_label(
      label = title,
      x = 0.5,
      y = 0.98,
      size = title_size,
      fontface = title_face,
      hjust = 0.5,
      vjust = 1
    )
}

tnf_plot = make_chord_panel(cellChat, 'TNF', 'TNF')
complement_plot = make_chord_panel(cellChat, 'COMPLEMENT', 'Complement')
mif_plot = make_chord_panel(cellChat, 'MIF', 'MIF')
spp1_plot = make_chord_panel(cellChat, 'SPP1', 'SPP1')
tgfb_plot = make_chord_panel(cellChat, 'TGFb', TeX('\\textbf{TGF$\\beta$$}'))
galectin_plot = make_chord_panel(cellChat, 'GALECTIN', 'Galectin')
sema4_plot = make_chord_panel(cellChat, 'SEMA4', 'SEMA4')
sema7_plot = make_chord_panel(cellChat, 'SEMA7', 'SEMA7')
light_plot = make_chord_panel(cellChat, 'LIGHT', 'LIGHT')
notch_plot = make_chord_panel(cellChat, 'NOTCH', 'Notch')
plau_plot = make_chord_panel(cellChat, 'PLAU', 'PLAU')
gdf_plot = make_chord_panel(cellChat, 'GDF', 'GDF')

figure_plot = plot_grid(tnf_plot, complement_plot, mif_plot, spp1_plot,
                        tgfb_plot, galectin_plot, sema4_plot, sema7_plot,
                        light_plot, notch_plot, plau_plot, gdf_plot,
                        nrow = 3,
                        labels = c('A', 'B', 'C', 'D', 
                                   'E', 'F', 'G', 'H',
                                   'I', 'J', 'K', 'L'),
                        label_size = 28)
save_plot('figure_5.png', figure_plot, nrow = 3, ncol = 4,
          base_height = 4, base_width = 4,
          path = figure_path)

rm(list = ls())
gc()