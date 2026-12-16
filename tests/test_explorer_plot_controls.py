import os
from pathlib import Path
import shutil
import subprocess
import unittest


ROOT = Path(__file__).parents[1]


class ExplorerPlotControlsTests(unittest.TestCase):
    def run_r(self, script):
        rscript = shutil.which("Rscript")
        self.assertIsNotNone(rscript, "Explorer plot tests require the declared R environment")
        result = subprocess.run([rscript, "--vanilla", "-"], input=script, text=True,
                                stdout=subprocess.PIPE, stderr=subprocess.STDOUT, cwd=ROOT,
                                env=dict(os.environ), timeout=120)
        self.assertEqual(result.returncode, 0, result.stdout)

    def test_volcano_uses_full_contrast_independently_of_de_table_filters(self):
        self.run_r('''
setwd("src/omnomnomics/workflow/R/shiny_app")
source("app.R")
root <- tempfile()
dir.create(root)
de_path <- file.path(root, "contrast.tsv")
tbl <- data.frame(gene_id=paste0("g", 1:7), baseMean=20,
                  log2FoldChange=c(2, 0.1, 3, -2, 1, NA, 2),
                  padj=c(.001, .01, .4, 0, NA, .001, 1.1))
utils::write.table(tbl, de_path, sep="\\t", row.names=FALSE, quote=FALSE)
contrast <- data.frame(contrast_id="B_vs_A", contrast_dir=root, de_table=de_path)
options(omnomnomics.desktop.index=list(
  de_root=root, qc_dir=root, qc_index=data.frame(),
  metadata=data.frame(sample_id=c("s1", "s2"), condition=c("A", "B")),
  analyses=list(results=list(analysis_id="results", analysis_dir=root, contrast_index=contrast))
))
points <- build_volcano_data(tbl)
stopifnot(identical(points$gene_id, paste0("g", 1:4)),
          identical(points$is_sig, c(TRUE, FALSE, FALSE, TRUE)),
          all(is.finite(points$neglog10padj)))

shiny::testServer(app_server, {
  session$setInputs(`analysis_selector-analysis_id`="results", `analysis_selector-contrast_id`="B_vs_A")
  original <- output[["volcano-volcano_plot"]]$src
  stopifnot(nrow(de_table$filtered_table()) == 2L,
            startsWith(original, "data:image/png;base64,"),
            grepl("Showing 4 of 7 features", output[["volcano-status"]], fixed=TRUE))
  session$setInputs(`de_table-gene_query`="missing", `de_table-padj_max`=0.01,
                    `de_table-lfc_min`=5, `de_table-base_mean_min`=100)
  stopifnot(nrow(de_table$filtered_table()) == 0L,
            identical(output[["volcano-volcano_plot"]]$src, original))
  session$setInputs(`volcano-alpha`=0.5, `volcano-lfc_cutoff`=0)
  stopifnot(!identical(output[["volcano-volcano_plot"]]$src, original),
            grepl("Showing 4 of 7 features", output[["volcano-status"]], fixed=TRUE))
  pdf <- output[["volcano-download_plot"]]
  stopifnot(rawToChar(readBin(pdf, "raw", 5L)) == "%PDF-")
})
''')

    def test_pca_uses_large_circles_and_named_group_colors(self):
        self.run_r('''
source("src/omnomnomics/workflow/R/de_shared/qc_plots.R")
scores <- data.frame(PC1=c(-2,-1,1,2), PC2=c(1,-1,1,-1), condition=c("A","A","B","B"))
colors <- c(A="#123456", B="#ABCDEF")
p <- plot_pca_scores(scores, color_by="condition", color_palette=colors)
points <- ggplot2::ggplot_build(p)$data[[1]]
stopifnot(all(points$size == 6), all(points$shape == 19), identical(points$colour, unname(colors[scores$condition])))
scores$condition <- "A"
one_group <- ggplot2::ggplot_build(plot_pca_scores(scores, color_by="condition", color_palette=colors))$data[[1]]
stopifnot(all(one_group$colour == colors[["A"]]))
names(scores)[3] <- "Cell group"
non_syntactic <- ggplot2::ggplot_build(plot_pca_scores(scores, color_by="Cell group", color_palette=colors))$data[[1]]
stopifnot(all(non_syntactic$colour == colors[["A"]]))
''')

    def test_pca_shape_groups_keep_all_samples_and_legend_keys(self):
        self.run_r('''
options(warn=2)
source("src/omnomnomics/workflow/R/de_shared/qc_plots.R")
subjects <- sprintf("F%03d", seq_len(24))
scores <- data.frame(PC1=seq_len(46), PC2=sin(seq_len(46)),
                     condition=rep(c("pre", "post"), 23),
                     Subject_ID=c(subjects, subjects[seq_len(22)]))
p <- plot_pca_scores(scores, color_by="condition", shape_by="Subject_ID")
built <- ggplot2::ggplot_build(p)
points <- built$data[[1]]
shapes <- built$plot$scales$get_scales("shape")
stopifnot(nrow(points) == 46L, !anyNA(points$shape), length(unique(points$shape)) == 24L,
          identical(points$shape[1:22], points$shape[25:46]),
          identical(as.vector(shapes$get_labels()), subjects), length(unique(points$colour)) == 2L)
pdf <- tempfile(fileext=".pdf")
ggplot2::ggsave(pdf, p, width=8, height=6)
stopifnot(rawToChar(readBin(pdf, "raw", 5L)) == "%PDF-")

scores$Subject_ID[1:2] <- c(NA, " ")
built <- ggplot2::ggplot_build(plot_pca_scores(scores, color_by="condition", shape_by="Subject_ID"))
shapes <- built$plot$scales$get_scales("shape")
stopifnot(!anyNA(built$data[[1]]$shape), all(built$data[[1]]$shape[1:2] == utf8ToInt("?")),
          "(Missing)" %in% shapes$get_labels())

scores$Subject_ID <- sprintf("F%03d", seq_len(46))
built <- ggplot2::ggplot_build(plot_pca_scores(scores, color_by="condition", shape_by="Subject_ID"))
stopifnot(identical(built$data[[1]]$label, scores$Subject_ID), nrow(built$data[[2]]) == 46L,
          length(unique(built$data[[2]]$colour)) == 2L)
''')

    def test_ora_and_gsea_keep_their_own_statistics(self):
        self.run_r('''
source("src/omnomnomics/workflow/R/de_shared/enrichment_plots.R")
ora <- data.frame(Description=c("Term A","Term B"), p.adjust=c(.001,.01), Count=c(8,12), method="ORA", direction="up")
dotplot <- ggplot2::ggplot_build(plot_cp_top_terms(ora))
stopifnot(length(dotplot$data) == 2, nrow(dotplot$data[[2]]) == 2, all(sort(dotplot$data[[2]]$x) == c(2,3)))
gsea <- data.frame(Description=c("Term A","Term B"), p.adjust=c(.001,.01), NES=c(2.4,-1.8), method="GSEA", direction="ranked")
bars <- ggplot2::ggplot_build(plot_cp_top_terms(gsea))$data[[2]]
stopifnot(nrow(bars) == 2, all(sort(bars$x) == c(-1.8,2.4)))
mixed <- rbind(gsea, transform(gsea, method="ORA"))
failure <- tryCatch(plot_cp_top_terms(mixed), error=identity)
stopifnot(inherits(failure, "error"))
''')

    def test_heatmap_distinguishes_one_match_from_no_overlap(self):
        self.run_r('''
source("src/omnomnomics/workflow/R/de_shared/plots_heatmap.R")
source("src/omnomnomics/workflow/R/de_shared/plots_boxplot.R")
source("src/omnomnomics/workflow/R/shiny_app/controls.R")
source("src/omnomnomics/workflow/R/shiny_app/modules/mod_heatmap.R")
qc_dir <- tempfile()
dir.create(qc_dir)
writeLines(c("gene_id\\ta1\\ta2\\tb1\\tb2", "g1.1\\t1\\t2\\t4\\t8", "g2\\t9\\t7\\t3\\t1"),
           file.path(qc_dir, "vst_matrix.tsv"))
md <- data.frame(sample_id=c("a1", "a2", "b1", "b2"), condition=c("A", "A", "B", "B"))
filtered <- shiny::reactiveVal(data.frame(gene_id="g1.9"))
style <- shiny::reactiveVal(default_heatmap_appearance())
shiny::testServer(mod_heatmap_server, args=list(
  project_index=shiny::reactive(list(qc_dir=qc_dir)),
  selected_contrast=shiny::reactive(data.frame(contrast_id="B_vs_A")),
  filtered_table=shiny::reactive(filtered()), metadata=shiny::reactive(md),
  plot_settings=list(heatmap_appearance=style, annotation_colors=function(annotation) NA)
), {
  session$setInputs(top_n=50, zscore_rows=FALSE)
  stopifnot(grepl("Only one selected feature matches", output$status, fixed=TRUE))
  filtered(data.frame(gene_id="absent"))
  session$flushReact()
  stopifnot(grepl("No overlap", output$status, fixed=TRUE))
  filtered(data.frame(gene_id=c("g1.1", "absent"), Geneid=c("g1.1", "g2")))
  session$flushReact()
  stopifnot(identical(output$status, "Rendering 2 features across 4 samples."))
  shared_style <- list(cellheight=14, cellwidth=32, border_color=NA_character_)
  style(shared_style)
  stopifnot(identical(appearance(), shared_style))
  pdf <- output$download_heatmap
  stopifnot(rawToChar(readBin(pdf, "raw", 5L)) == "%PDF-")
})
''')

    def test_numeric_edits_and_boxplot_grids(self):
        self.run_r('''
setwd("src/omnomnomics/workflow/R/shiny_app")
source("global.R")
qc_dir <- tempfile()
dir.create(qc_dir)
writeLines(c("gene_id\\ta1\\ta2\\tb1\\tb2", "g1.1\\t1\\t2\\t4\\t8", "g2\\t9\\t7\\t3\\t1",
             "g3\\t2\\t9\\t1\\t5", "g4\\t1\\t1\\t1\\t1"), file.path(qc_dir, "vst_matrix.tsv"))
md <- data.frame(sample_id=c("a1", "a2", "b1", "b2"), condition=c("A", "A", "B", "B"))
project <- shiny::reactive(list(qc_dir=qc_dir))
metadata <- shiny::reactive(md)
contrast <- shiny::reactive(data.frame(contrast_id="B_vs_A"))
de <- data.frame(gene_id=c("g1.9", "g2", "g3"), gene_symbol=c("Gene 1", "Gene 2", "Gene 3"),
                 padj=c(.001, .01, .02), log2FoldChange=c(2, -3, 5))
stopifnot(!nrow(filter_de_table(de, gene_query="[")))
withCallingHandlers(
  shiny::testServer(mod_qc_server, args=list(project_index=project, metadata=metadata), {
    session$setInputs(top_n=2, pc_x="PC1", pc_y="PC2", color_by="condition", shape_by="")
    original <- pca_scores()
    session$setInputs(top_n=NA_real_)
    stopifnot(top_n() == 2, identical(pca_scores(), original))
    session$setInputs(top_n=3)
    stopifnot(top_n() == 3, nrow(pca_scores()) == 4, nrow(topvar_matrix()) == 3)
    stopifnot(identical(output$status, "PCA rendered for 4 samples."))
  }),
  warning = function(w) if (grepl("Error in", conditionMessage(w), fixed=TRUE)) stop(w)
)
extra <- paste0("extra", seq_len(10))
cat(paste(extra, "1\\t2\\t3\\t5", sep="\\t"), file=file.path(qc_dir, "vst_matrix.tsv"),
    sep="\\n", append=TRUE)
de <- rbind(de, data.frame(gene_id=extra, gene_symbol=extra, padj=.02, log2FoldChange=2))
de_table <- shiny::reactiveVal(de)
title_color <- shiny::reactiveVal("#000000")
shiny::testServer(mod_boxplots_server, args=list(project_index=project, selected_contrast=contrast,
  filtered_table=de_table, metadata=metadata, plot_settings=list(
    group_by=function() "condition", colors_for=function(values, column) c(A="#123456", B="#ABCDEF"),
    boxplot_title_color=title_color
  )), {
  session$setInputs(top_n=3, group_col="condition", gene_mode="top_n")
  stopifnot(nrow(boxplot_df()) == 12, length(unique(boxplot_df()$gene_label)) == 3,
            identical(make_boxplot(boxplot_df())$theme$strip.text$colour, "#000000"),
            nrow(ggplot2::ggplot_build(make_boxplot(boxplot_df()))$layout$layout) == 3)
  session$setInputs(top_n=NA_real_)
  stopifnot(length(selected_features()) == 3)
  session$setInputs(top_n=1)
  stopifnot(identical(unname(selected_features()), "g1.1"))
  session$setInputs(top_n=13)
  stopifnot(page_count() == 2, nlevels(displayed_boxplots()$gene_label) == 12)
  session$setInputs(page="2")
  stopifnot(nlevels(displayed_boxplots()$gene_label) == 1, nlevels(boxplot_df()$gene_label) == 13)
  session$setInputs(top_n=2, direction="up")
  stopifnot(identical(unname(selected_features()), c("g1.1", "g3")))
  session$setInputs(direction="down")
  stopifnot(identical(unname(selected_features()), "g2"), nlevels(boxplot_df()$gene_label) == 1)
  de_table(de[de$log2FoldChange >= 0, ])
  session$flushReact()
  stopifnot(!length(selected_features()), grepl("No downregulated features", output$status, fixed=TRUE))
  de_table(de[setdiff(names(de), "log2FoldChange")])
  session$flushReact()
  stopifnot(!length(selected_features()), grepl("requires log2FoldChange", output$status, fixed=TRUE))
  de_table(de)
  session$setInputs(direction="all")
  stopifnot(identical(unname(selected_features()), c("g1.1", "g2")))
  session$setInputs(direction="down", gene_mode="custom", gene_pick=c("g3", "g1.1"))
  stopifnot(identical(levels(boxplot_df()$gene_label), c("Gene 3", "Gene 1")),
            nrow(boxplot_df()) == 8,
            nrow(ggplot2::ggplot_build(make_boxplot(boxplot_df()))$layout$layout) == 2)
  title_color("#9A2146")
  stopifnot(identical(make_boxplot(boxplot_df())$theme$strip.text$colour, "#9A2146"))
  pdf <- output$download_boxplot
  stopifnot(rawToChar(readBin(pdf, "raw", 5L)) == "%PDF-")
})
''')

    def test_square_distance_heatmap_and_top_variable_metadata(self):
        self.run_r('''
setwd("src/omnomnomics/workflow/R/shiny_app")
source("global.R")
qc_dir <- tempfile()
dir.create(qc_dir)
set.seed(12)
samples <- paste0("S", seq_len(10))
vst <- as.data.frame(matrix(rnorm(150), nrow=15, dimnames=list(NULL, samples)))
utils::write.table(data.frame(gene_id=paste0("g", seq_len(15)), vst), file.path(qc_dir, "vst_matrix.tsv"),
                   sep="\\t", row.names=FALSE, quote=FALSE)
md <- data.frame(sample_id=rev(samples), condition=rep(c("pre", "post"), 5),
                 batch=rep(c("one", "two"), each=5), Sex=c("", rep(c("F", "M"), 4), "F"),
                 time=c(Inf, seq_len(9)))
style <- shiny::reactiveVal(default_heatmap_appearance())
shiny::testServer(mod_qc_server, args=list(
  project_index=shiny::reactive(list(qc_dir=qc_dir)), metadata=shiny::reactive(md),
  plot_settings=list(heatmap_appearance=style, annotation_colors=function(annotation) NA,
                     group_by=function() "condition", pca_size=function() 6,
                     colors_for=function(values, column) NULL)
), {
  session$setInputs(top_n=5, pc_x="PC1", pc_y="PC2", color_by="condition", shape_by="",
                    distance_annotation_cols=c("condition", "time", "Sex", "absent"),
                    topvar_annotation_cols=c("batch", "Sex", "absent"))
  stopifnot(identical(dim(topvar_matrix()), c(5L, 10L)), identical(colnames(topvar_matrix()), rev(samples)),
            identical(topvar_annotations(), data.frame(batch=md$batch, Sex=c(NA, md$Sex[-1]), row.names=rev(samples))),
            startsWith(output$topvar_heatmap$src, "data:image/png;base64,"))
  distances <- distance_matrix()
  stopifnot(identical(dim(distances), c(10L, 10L)), isSymmetric(distances),
            identical(rownames(distances), rev(samples)),
            identical(distance_annotations(),
                      data.frame(condition=md$condition, time=c(NA, md$time[-1]),
                                 Sex=c(NA, md$Sex[-1]), row.names=rev(samples))),
            distance_appearance()$cellheight == 10, distance_appearance()$cellwidth == 10)
  distance_plot <- output$distance_plot
  stopifnot(startsWith(distance_plot$src, "data:image/png;base64,"),
            distance_plot$width == distance_plot$height,
            output$topvar_heatmap$height == 700)
  session$setInputs(top_n=6, topvar_annotation_cols=character(0))
  stopifnot(identical(dim(topvar_matrix()), c(6L, 10L)), is.null(topvar_annotations()),
            identical(dim(distance_matrix()), c(10L, 10L)), "condition" %in% names(distance_annotations()))
  session$setInputs(distance_annotation_cols=character(0))
  stopifnot(is.null(distance_annotations()), !identical(distance_plot$src, output$distance_plot$src))
  style(list(cellheight=NA_real_, cellwidth=12, border_color=NA_character_))
  session$flushReact()
  stopifnot(identical(distance_appearance(), list(cellheight=12, cellwidth=12, border_color=NA_character_)),
            output$topvar_heatmap$height == 700)
  style(list(cellheight=8, cellwidth=12, border_color="#123456"))
  session$flushReact()
  stopifnot(identical(distance_appearance(), list(cellheight=8, cellwidth=8, border_color="#123456")),
            output$topvar_heatmap$width == heatmap_plot_size(10, 12, "auto"),
            output$topvar_heatmap$height == heatmap_plot_size(6, 8, 700))
})
''')

    def test_decoupler_contrast_bars_and_sample_heatmap(self):
        self.run_r('''
setwd("src/omnomnomics/workflow/R/shiny_app")
source("global.R")
contrast <- tempfile()
dir.create(file.path(contrast, "decoupler"), recursive=TRUE)
label <- "B+vs_A"
write_result <- function(scope, regulators, conditions, scores, category="progeny_pathways") {
  utils::write.table(data.frame(source=regulators, condition=conditions, score=scores),
    file.path(contrast, "decoupler", paste(label, scope, category, "tsv", sep=".")),
    sep="\\t", row.names=FALSE, quote=FALSE)
}
sample_ids <- sprintf("S%02d", 1:46)
write_result("DE_genes", c("JAK-STAT", "TGFb"), label, c(4, -2))
write_result("all_genes", c(rep("JAK-STAT", 46), "TGFb"),
             c(sample_ids, "S01"), c(-6, seq(6, 9, length.out=45), 1))
write_result("all_genes", "STAT3", "001", 0, "TF_network_activity")
selected <- function() data.frame(contrast_id=label, contrast_dir=contrast)
shiny::testServer(mod_enrichment_server, args=list(selected_contrast=selected), {
  session$setInputs(dc_include_all_genes=FALSE)
  bar <- output$dc_plot_progeny_pathways
  stopifnot(all(decoupler_payload()$scope == "DE_genes"), !length(dc_sample_heatmaps()),
            startsWith(bar$src, "data:image/png;base64,"))
  session$setInputs(dc_include_all_genes=TRUE)
  result <- dc_contrast_split()$progeny_pathways
  plot <- plot_decoupler_top(result)
  matrix <- dc_sample_heatmaps()$progeny_pathways
  stopifnot(nrow(result) == 2L, identical(levels(plot$data$source), c("TGFb", "JAK-STAT")),
            identical(plot$data$score, c(-2, 4)),
            identical(bar$src, output$dc_plot_progeny_pathways$src),
            identical(dim(matrix), c(2L, 46L)), identical(colnames(matrix), sample_ids),
            matrix["JAK-STAT", "S01"] == -6, matrix["JAK-STAT", "S46"] == 9,
            matrix["TGFb", "S01"] == 1, is.na(matrix["TGFb", "S02"]),
            identical(names(dc_contrast_split()), "progeny_pathways"),
            identical(colnames(dc_sample_heatmaps()$TF_network_activity), "001"),
            grepl("S01", output$dc_table, fixed=TRUE),
            startsWith(output$dc_samples_progeny_pathways$src, "data:image/png;base64,"),
            startsWith(output$dc_samples_tf_network_activity$src, "data:image/png;base64,"))
  session$setInputs(dc_top_n=1)
  stopifnot(identical(rownames(dc_sample_heatmaps()$progeny_pathways), "JAK-STAT"),
            startsWith(output$dc_samples_progeny_pathways$src, "data:image/png;base64,"))
  session$setInputs(dc_include_all_genes=FALSE)
  stopifnot(!length(dc_sample_heatmaps()))
})
mixed <- data.frame(source=c("near zero", "positive", "negative"), score=c(.5, 6, -8))
top <- plot_decoupler_top(mixed, top_n=2L)
scale <- ggplot2::ggplot_build(top)$plot$scales$get_scales("fill")
stopifnot(identical(top$data$score, c(-8, 6)),
          identical(levels(top$data$source), c("negative", "positive")),
          identical(toupper(scale$map(c(-8, 0))), c("#2166AC", "#F5F5F5")))
single <- decoupler_sample_matrix(data.frame(source="TGFb", condition="S01", score=0))
stopifnot(identical(dim(single), c(1L, 1L)), single[1L, 1L] == 0,
          is.null(decoupler_sample_matrix(data.frame(source="TGFb", condition="S01", score=c(0, 1)))))
''')

    def test_group_color_overrides_and_gradient_presets(self):
        self.run_r('''
source("src/omnomnomics/workflow/R/de_shared/explorer_colors.R")
source("src/omnomnomics/workflow/R/shiny_app/controls.R")
source("src/omnomnomics/workflow/R/shiny_app/modules/mod_settings.R")
settings_html <- htmltools::renderTags(mod_settings_ui("settings"))$html
stopifnot(all(vapply(c("settings-cell_height", "settings-cell_width", "settings-show_borders",
                      "settings-border_color", "settings-boxplot_title_color"),
                     grepl, logical(1), x=settings_html, fixed=TRUE)))
stopifnot(explorer_color_id("condition", "A-B") != explorer_color_id("condition", "A.B"))
gradient <- explorer_palette(5, "gradient", "#175A81", "#DA845C")
stopifnot(length(gradient) == 5, toupper(gradient[[1]]) == "#175A81", toupper(gradient[[5]]) == "#DA845C")
md <- shiny::reactiveVal(data.frame(sample_id=c("a1","a2","b1","b2"), condition=c("A","A","B","B"),
                                   batch=c("X","Y","X","Y"), sex=c("F","M","M","F"),
                                   age=c(40, 35, 40, 55), time=c(0, 0, 1, 2)))
shiny::testServer(mod_settings_server, args=list(metadata=shiny::reactive(md())), {
  session$setInputs(group_by="condition", preset="coastal", pca_size=5)
  stopifnot(boxplot_title_color() == "#000000")
  session$setInputs(boxplot_title_color="#9A2146")
  stopifnot(boxplot_title_color() == "#9A2146")
  tracks <- md()[c("condition", "batch", "sex")]
  defaults <- annotation_colors(tracks)
  stopifnot(length(unique(unlist(defaults))) == sum(lengths(defaults)),
            identical(annotation_colors(tracks[c("sex", "batch")]), defaults[c("sex", "batch")]),
            identical(annotation_colors(tracks["batch"]), defaults["batch"]))
  mixed <- annotation_colors(md()[c("condition", "age", "time")])
  stopifnot(identical(mixed$condition, defaults$condition),
            length(unique(mixed$age)) == 4L, length(unique(mixed$time)) == 4L,
            mixed$age[[4L]] != mixed$time[[4L]],
            identical(annotation_colors(md()[1:2, "age", drop=FALSE]), mixed["age"]))
  override <- stats::setNames(list("#123456"), explorer_color_id("condition", "A"))
  do.call(session$setInputs, override)
  colors <- colors_for(c("B", "A"), "condition")
  stopifnot(colors[["A"]] == "#123456", colors[["B"]] == "#D77A63")
  stopifnot(identical(colors_for("A", "condition"), colors))
  stopifnot(identical(annotation_colors(tracks)$condition, colors))
  stopifnot(identical(heatmap_appearance(), default_heatmap_appearance()))
  session$setInputs(cell_height=14, cell_width=32, border_color="#123456", show_borders=TRUE)
  stopifnot(identical(heatmap_appearance(), list(cellheight=14, cellwidth=32, border_color="#123456")))
  session$setInputs(cell_height=NA_real_, show_borders=FALSE)
  stopifnot(heatmap_appearance()$cellheight == 14, is.na(heatmap_appearance()$border_color))
  session$setInputs(cell_width=0, show_borders=TRUE)
  stopifnot(is.na(heatmap_appearance()$cellwidth), heatmap_appearance()$border_color == "#123456")
})
''')


if __name__ == "__main__":
    unittest.main()
