# Figures for the README and docs. Reads docs/figures/results_long.csv
# (uv run scripts/tables.py --long results > docs/figures/results_long.csv).
# Usage: Rscript scripts/plots.R

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
})

fig_dir <- "docs/figures"
dt_all <- fread(file.path(fig_dir, "results_long.csv"))
dt <- dt_all[startsWith(size, "parse")]

# one per framework family; bixverse is the R package, bixverse-py takes the logo navy
family_cols <- c(
  bixverse = "#7D8A2E",
  `bixverse-py` = "#1F5A8C",
  Scanpy = "#F0805C",
  `Scanpy + scbix` = "#3BA7CF",
  scrapper = "#00A888",
  Seurat = "#6A4CE2",
  CyteArc = "#D28E05",
  brisc = "#9E3B2B",
  omicverse = "#EE7FAC"
)
surface <- "#fcfcfb"
ink <- "#0b0b0b"
ink_2 <- "#52514e"
grid_col <- "#e4e3df"

column_order <- c(
  "bixverse mtx", "bixverse h5ad", "bixverse zarr",
  "bixverse-py mtx", "bixverse-py h5ad", "bixverse-py zarr",
  "Scanpy mtx", "Scanpy h5ad", "Scanpy zarr", "Scanpy dask", "Scanpy dask zarr",
  "Scanpy + scbix mtx", "Scanpy + scbix h5ad", "Scanpy + scbix zarr",
  "scrapper mtx", "scrapper h5ad",
  "Seurat std mtx", "Seurat std h5ad", "Seurat BPCells",
  "CyteArc mtx", "CyteArc h5ad", "brisc h5ad",
  "omicverse h5ad", "omicverse disk"
)
step_order <- c(
  "load", "qc", "normalise", "hvg", "pca", "harmony", "knn_snn", "cluster",
  "cluster_fast", "umap", "dge", "tsne_default", "tsne_fft", "tsne_quick"
)
size_labels <- c(
  parse_100k = "100k (69,412 cells)",
  parse_500k = "500k (346,259 cells)",
  parse_full = "full (684,932 cells)"
)

# Scanpy + scbix counts as its own framework
family_of <- function(x) sub("^(Scanpy \\+ scbix|\\S+).*", "\\1", x)

dt[, family := family_of(column)]
dt[, column := factor(column, levels = column_order)]
dt[, step := factor(step, levels = step_order)]

# heatmaps are split by framework, so the tile labels drop the family name
run_label <- function(x) sub("^(Scanpy \\+ scbix|\\S+) ", "", x)
# the data keep "bixverse" for the R package, the figures spell it out
show_r <- function(x) sub("^bixverse(?= |$)", "bixverse (R)", x, perl = TRUE)
split_gap <- unit(0.3, "cm")

theme_bench <- function(base_size = 10) {
  theme_minimal(base_size = base_size) +
    theme(
      plot.background = element_rect(fill = surface, colour = NA),
      panel.background = element_rect(fill = surface, colour = NA),
      panel.grid.major = element_line(colour = grid_col, linewidth = 0.3),
      panel.grid.minor = element_blank(),
      text = element_text(colour = ink),
      axis.text = element_text(colour = ink_2),
      plot.title = element_text(face = "bold", size = base_size + 1),
      plot.subtitle = element_text(colour = ink_2),
      plot.caption = element_text(colour = ink_2, hjust = 0),
      legend.position = "bottom",
      strip.text = element_text(face = "bold", hjust = 0)
    )
}

#### figure 1: time and memory per size ---------------------------------------

run_summary <- function(d) {
  d[, .(
    family = family_of(column[1]),
    # a run that died in a tSNE step still has a time without tSNE
    died = {
      bad <- status != "ok" & !grepl("^tsne", step)
      if (any(bad)) paste(status[bad][1], "at", step[bad][1]) else NA_character_
    },
    no_tsne = sum(seconds[!grepl("^tsne|^cluster_fast", step)], na.rm = TRUE),
    peak_gb = peak_gb[1]
  ), by = .(column, size)]
}

runs <- run_summary(dt)
runs[, status := fifelse(is.na(died), "ok", "failed")]
runs[status != "ok", no_tsne := NA_real_]

scaling_bars <- function(labels, title, file) {
  r <- run_summary(dt_all[size %in% names(labels)])
  r[!is.na(died), no_tsne := NA_real_]
  r[, size_label := factor(labels[size], levels = labels)]
  r[, column := factor(column, levels = rev(column_order))]
  x_min <- 1

  p_time <- ggplot(r, aes(y = column)) +
    geom_col(aes(x = no_tsne, fill = family), width = 0.75, na.rm = TRUE) +
    geom_text(
      aes(x = no_tsne, label = format(round(no_tsne), big.mark = ",", trim = TRUE)),
      hjust = -0.15, size = 3.6, colour = ink, na.rm = TRUE
    ) +
    geom_text(
      data = r[!is.na(died)], aes(x = x_min, label = died),
      hjust = 0, size = 3.6, colour = ink_2, nudge_x = 0.02
    ) +
    scale_x_log10(
      limits = c(x_min, NA), oob = scales::oob_keep, breaks = c(1, 10, 100, 1000), labels = c("1 s", "10 s", "100 s", "1,000 s"),
      expand = expansion(mult = c(0, 0.3))
    ) +
    scale_y_discrete(labels = show_r) +
    facet_wrap(~size_label, nrow = 1) +
    labs(title = "Without tSNE", x = NULL, y = NULL)

  p_mem <- ggplot(r, aes(y = column)) +
    geom_col(aes(x = peak_gb, fill = family), width = 0.75) +
    geom_vline(xintercept = 24, linetype = "dotted", colour = ink_2) +
    geom_text(
      aes(
        x = peak_gb, label = paste0(sprintf("%.1f", peak_gb), fifelse(is.na(died), "", ", died")),
        hjust = fifelse(peak_gb > 18, 1.1, -0.15), colour = peak_gb > 18
      ),
      size = 3.6, show.legend = FALSE
    ) +
    scale_colour_manual(values = c(`FALSE` = ink, `TRUE` = "#ffffff")) +
    scale_x_continuous(breaks = c(0, 8, 16, 24), labels = c("0", "8", "16", "24"),
                       expand = expansion(mult = c(0, 0.08))) +
    scale_y_discrete(labels = show_r) +
    facet_wrap(~size_label, nrow = 1) +
    labs(title = "Peak memory (GB); dotted: the 24 GB cap", x = NULL, y = NULL)

  p <- (p_time / p_mem) + plot_layout(guides = "collect") +
    plot_annotation(
      title = title,
      subtitle = "Under a 24 GB, 8 core cap. One repeat per run; a run that died shows where.",
      caption = paste(
        "Docker runs only; the native bixverse runs (CPU, wgpu, MLX) are in their own table in docs/results_1m.md.",
        "DGE: brisc runs a detection-rate ranking and omicverse a COSG score, neither a test. A run that timed out or failed in tSNE keeps its time without tSNE.",
        sep = "\n"
      ),
      theme = theme_bench(14)
    ) &
    scale_fill_manual(values = family_cols, labels = show_r, name = NULL) &
    theme_bench(14) &
    theme(panel.grid.major.y = element_blank(), legend.position = "bottom")

  ggsave(file.path(fig_dir, paste0(file, ".png")), p, width = 14, height = 13.5, dpi = 300, bg = surface)
  ggsave(file.path(fig_dir, paste0(file, ".pdf")), p, width = 14, height = 13.5, bg = surface)
}

scaling_bars(
  c(splat_100k = "100k (96,342 cells)", splat_500k = "500k (482,409 cells)", splat_1m = "1M (964,763 cells)"),
  "Splat simulation: time and memory", "scaling_splat"
)
scaling_bars(size_labels, "Parse 1M PBMC: time and memory", "scaling_pbmc")

#### figure 2: per-step heatmap, each step scaled across frameworks -----------

# from the bixverse logo: navy to steel blue, off-white midpoint, coral to terracotta;
# missing tiles are grey
step_ramp <- c("#25354A", "#507590", "#76A2B4", "#EEEFEE", "#F59878", "#D9785F", "#BF655B", "#8A3B33")
missing_fill <- "#D9D9D6"
no_step <- list(
  bixverse = "normalise",
  `bixverse-py` = "normalise",
  Scanpy = c("cluster_fast", "tsne_quick"),
  `Scanpy + scbix` = c("cluster_fast", "tsne_quick"),
  Seurat = c("cluster_fast", "tsne_quick"),
  scrapper = c("tsne_default", "tsne_fft"),
  CyteArc = c("cluster_fast", "tsne_default", "tsne_fft", "tsne_quick"),
  brisc = c("cluster_fast", "tsne_default", "tsne_fft", "tsne_quick"),
  omicverse = c("normalise", "cluster_fast", "tsne_fft", "tsne_quick")
)
total_step <- c(time = "total (no tSNE)", memory = "peak (whole run)")
ratio_cap <- log2(32)

# metric "time": seconds per step; "memory": peak anon GB inside each step's
# window, from the 1 s samples. The memory a step holds includes what earlier
# steps left resident, so it is the footprint during the step, not its increment.
step_heatmap <- function(labels, title, file, height, width = 16, base_size = 10, text_size = 2.4,
                         metric = "time", caption = NULL) {
  tot_name <- total_step[[metric]]
  d <- dt_all[size %in% names(labels)]
  d[, family := family_of(column)]
  d[, value := if (metric == "time") seconds else step_peak_gb]
  # a run that died in a tSNE step still has a total without tSNE
  tot <- d[, {
    died <- any(status != "ok" & !grepl("^tsne", step))
    .(
      step = tot_name,
      value = if (died) NA_real_ else if (metric == "time") {
        sum(seconds[!grepl("^tsne|^cluster_fast", step)], na.rm = TRUE)
      } else {
        peak_gb[1]
      },
      status = if (died) "failed" else "ok"
    )
  }, by = .(column, size, family)]
  d <- rbind(d[, .(column, size, family, step, value, status)], tot)
  grid <- unique(d[, .(column, size, family)])[, .(step = c(step_order, tot_name)), by = .(column, size, family)]
  d <- merge(grid, d, by = c("column", "size", "family", "step"), all.x = TRUE)
  d[, lab := fcase(
    mapply(function(f, s) s %in% no_step[[f]], family, step), "n/a",
    !is.na(status) & status != "ok", sub(" ", "\n", status),
    is.na(value), "-",
    rep(metric == "memory", .N), sprintf("%.1f", value),
    value < 10, sprintf("%.1f", value),
    default = format(round(value), big.mark = ",", trim = TRUE)
  )]
  # * marks a DGE step that is not a Wilcoxon or AUC test
  if (metric == "time") {
    d[step == "dge" & family %in% c("brisc", "omicverse") & !lab %in% c("n/a", "-"),
      lab := paste0(lab, "*")]
  }
  d[!is.na(status) & status != "ok", value := NA_real_]
  # log2 ratio to the best run that finished the step, capped at 32x and put
  # on 0 to 1: unlike a min-max scale, 200 s against 201 s stays one colour.
  # Floored (1 s, 0.25 GB), so sub-second steps, lazy (0 s) normalisation and
  # near-empty processes don't blow up the ratio
  floor_val <- if (metric == "time") 1 else 0.25
  d[, scaled := {
    s <- pmax(value, floor_val)
    pmin(log2(s / suppressWarnings(min(s, na.rm = TRUE))), ratio_cap) / ratio_cap
  }, by = .(size, step)]
  d <- d[, if (any(!is.na(value))) .SD, by = .(size, step)]
  d[, size_label := factor(labels[size], levels = labels)]
  d[, column := factor(column, levels = column_order)]
  d[, family := factor(family, levels = names(family_cols))]
  d[, step := factor(step, levels = rev(c(step_order, tot_name)))]
  d[, light := is.na(scaled) | (scaled > 0.2 & scaled < 0.6)]

  p <- ggplot(d, aes(column, step)) +
    geom_tile(aes(fill = scaled), colour = surface, linewidth = 0.8) +
    geom_text(aes(label = lab, colour = light), size = text_size, lineheight = 0.85, show.legend = FALSE) +
    scale_fill_gradientn(
      colours = step_ramp, limits = c(0, 1), na.value = missing_fill,
      breaks = log2(c(1, 2, 4, 8, 16, 32)) / ratio_cap,
      labels = c(if (metric == "time") "fastest" else "leanest", "2x", "4x", "8x", "16x", "32x+"),
      name = if (metric == "time") "against the fastest" else "against the leanest"
    ) +
    scale_colour_manual(values = c(`FALSE` = "#ffffff", `TRUE` = ink)) +
    scale_x_discrete(labels = run_label, expand = c(0, 0)) +
    scale_y_discrete(expand = c(0, 0)) +
    facet_grid(size_label ~ family, scales = "free", space = "free", axes = "all_x",
               labeller = labeller(family = show_r)) +
    labs(
      title = title,
      subtitle = if (metric == "time") {
        paste(
          "Seconds per step. Colour is the ratio to the fastest run that finished that step at that size",
          "(times under 1 s count as 1 s), capped at 32x.",
          sep = if (width < 13) "\n" else " "
        )
      } else {
        paste(
          "Peak memory (GB, anon) during each step, including what earlier steps keep resident; sampled once a second.",
          "Colour is the ratio to the leanest run at that step and size (under 0.25 GB counts as 0.25 GB), capped at 32x.",
          sep = "\n"
        )
      },
      caption = if (!is.null(caption)) caption else paste(
        "Grey: n/a (step not in that framework), OOM, TIMEOUT or error where the run died, - not reached.",
        "DGE*: brisc ranks by detection rate and omicverse by COSG score, with no test; the rest run Wilcoxon or AUC.",
        "Docker runs only; the native bixverse runs are in their own table.",
        "bixverse (R), bixverse-py and scbix build their tSNE kNN with kmknn.",
        if (metric == "memory") {
          "Steps under ~1 s read the sample nearest their midpoint."
        } else {
          "cluster_fast and the tSNE steps are not in the total."
        },
        sep = "\n"
      ),
      x = NULL, y = NULL
    ) +
    theme_bench(base_size) +
    theme(
      panel.grid.major = element_blank(),
      panel.spacing.x = split_gap,
      panel.spacing.y = unit(0.6, "cm"),
      axis.text.x = element_text(angle = 35, hjust = 1),
      strip.text.x = element_text(hjust = 0.5),
      strip.text.y = element_text(hjust = 0.5),
      strip.clip = "off",
      legend.key.width = unit(1.6, "cm")
    )
  # the size is in the title already
  if (length(labels) == 1) p <- p + theme(strip.text.y = element_blank())

  ggsave(file.path(fig_dir, paste0(file, ".png")), p, width = width, height = height, dpi = 300, bg = surface)
  ggsave(file.path(fig_dir, paste0(file, ".pdf")), p, width = width, height = height, bg = surface)
}

splat_labels <- c(splat_100k = "100k (96,342 cells)", splat_500k = "500k (482,409 cells)", splat_1m = "1M (964,763 cells)")
metric_title <- c(time = "Wall time per step", memory = "Peak memory per step")
metric_file <- c(time = "steps_heatmap", memory = "steps_memory_heatmap")

for (m in names(metric_title)) {
  step_heatmap(splat_labels, paste0(metric_title[[m]], ": Splat simulation"), paste0(metric_file[[m]], "_splat"), 18, metric = m)
  step_heatmap(size_labels, paste0(metric_title[[m]], ": Parse 1M PBMC"), paste0(metric_file[[m]], "_pbmc"), 18, metric = m)

  # one figure per size, larger type
  for (lst in list(list(splat_labels, "Splat simulation", "splat"), list(size_labels, "Parse 1M PBMC", "pbmc"))) {
    for (k in names(lst[[1]])) {
      step_heatmap(
        lst[[1]][k], paste0(metric_title[[m]], ": ", lst[[2]], ", ", lst[[1]][k]),
        paste0(metric_file[[m]], "_", lst[[3]], "_", sub(".*_", "", k)),
        height = 11, width = 18.5, base_size = 14, text_size = 3.6, metric = m
      )
    }
  }
}

#### figure 3: speed-up per step against a Scanpy reference ------------------

# normalisation is deferred in Dask, scrapper (normalizeCounts(delayed = TRUE)), BPCells and CyteArc:
# the cost lands in later steps, so a fold change against or of it is meaningless
lazy_cols <- c("Scanpy dask", "Scanpy dask zarr", "scrapper mtx", "scrapper h5ad", "Seurat BPCells", "CyteArc mtx", "CyteArc h5ad")

speedup_plot <- function(size_key, ref_col, title, subtitle, caption, file, height) {
  d <- dt[size == size_key & status == "ok"]
  survivors <- runs[size == size_key & status == "ok" & column != ref_col, as.character(column)]
  tot <- runs[size == size_key & status == "ok", .(column, step = "total (no tSNE)", seconds = no_tsne)]
  fc <- rbind(d[, .(column, step = as.character(step), seconds)], tot)
  ref <- fc[column == ref_col, .(step, ref_s = seconds)]
  fc <- merge(fc[column %in% survivors], ref, by = "step")
  fc[, fold := ref_s / seconds]
  fc[, lazy := step == "normalise" & (column %in% lazy_cols | ref_col %in% lazy_cols)]
  fc[lazy == TRUE, fold := NA_real_]
  fc[, step := factor(step, levels = c(step_order, "total (no tSNE)"))]
  fc[, family := factor(family_of(column), levels = names(family_cols))]
  fc[, column := factor(column, levels = rev(column_order))]
  fc[, lab := fcase(
    lazy, "lazy",
    fold >= 10, sprintf("%.0fx", fold),
    fold < 0.1, sprintf("%.2fx", fold),
    default = sprintf("%.1fx", fold)
  )]
  lim <- log2(32)

  p <- ggplot(fc, aes(step, column)) +
    geom_tile(aes(fill = pmax(pmin(log2(fold), lim), -lim)), colour = surface, linewidth = 0.8) +
    geom_text(
      aes(label = lab, colour = !is.na(fold) & (log2(fold) < -2 | log2(fold) > 2.7)),
      size = 3.6, show.legend = FALSE
    ) +
    scale_colour_manual(values = c(`FALSE` = ink, `TRUE` = "#ffffff")) +
    # the heatmap ramp reversed, beige pinned to "same"
    scale_fill_gradientn(
      colours = rev(step_ramp), values = c(0, 0.125, 0.25, 0.375, 0.5, 2 / 3, 5 / 6, 1),
      na.value = missing_fill,
      limits = c(-lim, lim),
      breaks = log2(c(1 / 16, 1 / 4, 1, 4, 16)),
      labels = c("16x slower", "4x slower", "same", "4x faster", "16x faster"),
      name = NULL
    ) +
    scale_x_discrete(expand = c(0, 0)) +
    scale_y_discrete(labels = run_label, expand = c(0, 0)) +
    facet_grid(family ~ ., scales = "free_y", space = "free_y", switch = "y",
               labeller = labeller(family = show_r)) +
    labs(title = title, subtitle = subtitle, caption = caption, x = NULL, y = NULL) +
    theme_bench(14) +
    theme(
      panel.grid.major = element_blank(),
      panel.spacing.y = split_gap,
      strip.placement = "outside",
      strip.text.y.left = element_text(angle = 0, hjust = 1),
      strip.clip = "off",
      axis.text.x = element_text(angle = 35, hjust = 1),
      legend.key.width = unit(2.2, "cm")
    )

  ggsave(file.path(fig_dir, paste0(file, ".png")), p, width = 13, height = height, dpi = 300, bg = surface)
  ggsave(file.path(fig_dir, paste0(file, ".pdf")), p, width = 13, height = height, bg = surface)
}

speedup_plot(
  "parse_500k", "Scanpy h5ad",
  title = "Speed-up per step against in-memory Scanpy (h5ad), 500k",
  subtitle = "The largest size in-memory Scanpy finishes without hitting the 24 GB cap. Only runs that got through DGE.",
  caption = paste(
    "bixverse (R) and bixverse-py normalise during load, omicverse in its hvg step. lazy: normalisation is deferred and its cost lands in later steps.",
    "DGE: brisc ranks by detection rate and omicverse by COSG score, with no test; the rest run Wilcoxon or AUC.",
    "tsne_quick (qdtsne) and cluster_fast (Leiden on k-means centroids) are not shown and not in the total.",
    sep = "\n"
  ),
  file = "speedup_vs_scanpy_500k",
  height = 9
)

speedup_plot(
  "parse_full", "Scanpy dask zarr",
  title = "Speed-up per step against Scanpy with Dask on Zarr, full data set",
  subtitle = "In-memory Scanpy from mtx and Zarr dies at load, Dask from h5ad times out in DGE. Only runs that got through DGE.",
  caption = paste(
    "bixverse (R) and bixverse-py normalise during load, omicverse in its hvg step; Dask defers normalisation, so the normalise column carries no fold change.",
    "DGE: brisc ranks by detection rate and omicverse by COSG score, with no test; the rest run Wilcoxon or AUC.",
    sep = "\n"
  ),
  file = "speedup_vs_scanpy_dask_full",
  height = 8
)

#### figure 4: cold vs warm load ------------------------------------------------

# warm_long.csv: uv run scripts/tables.py --warm results > docs/figures/warm_long.csv
wl <- fread(file.path(fig_dir, "warm_long.csv"))
short_labels <- sub(" .*", "", splat_labels)
wl[, size_label := factor(short_labels[size], levels = short_labels)]
wl[, start := factor(start, levels = c("cold", "warm"))]
wl[, family := family_of(framework)]

fig4 <- ggplot(wl, aes(size_label, seconds, fill = start)) +
  geom_col(position = position_dodge(width = 0.8), width = 0.75) +
  geom_text(
    aes(label = sprintf(ifelse(seconds < 10, "%.1f s", "%.0f s"), seconds)),
    position = position_dodge(width = 0.8), vjust = -0.4, size = 2.8, colour = ink
  ) +
  facet_wrap(~framework, nrow = 1, labeller = as_labeller(show_r)) +
  scale_fill_manual(values = c(cold = step_ramp[3], warm = step_ramp[1]), name = NULL) +
  scale_y_continuous(
    labels = scales::label_number(suffix = " s"),
    expand = expansion(mult = c(0, 0.1))
  ) +
  labs(
    title = "Load: cold conversion against a warm reconnect",
    subtitle = "Warm reopens what the cold run wrote to disk. One repeat each, run straight after the cold run.",
    caption = "Splat simulation, cold load from mtx. BPCells warm reopens the pre-filtered, pre-QC matrix; CyteArc warm reopens its store.",
    x = NULL, y = NULL
  ) +
  theme_bench() +
  theme(panel.grid.major.x = element_blank())

ggsave(file.path(fig_dir, "warm_start.png"), fig4, width = 11, height = 3.6, dpi = 300, bg = surface)
ggsave(file.path(fig_dir, "warm_start.pdf"), fig4, width = 11, height = 3.6, bg = surface)

#### figure 5: native GPU against native CPU ------------------------------------

# native_long.csv: uv run scripts/tables.py --native-long results > docs/figures/native_long.csv
nl_all <- fread(file.path(fig_dir, "native_long.csv"))
native_sizes <- c(
  splat_100k = "Splat 100k", parse_100k = "PBMC 100k",
  splat_500k = "Splat 500k", parse_500k = "PBMC 500k",
  splat_1m = "Splat 1M", parse_full = "PBMC full"
)
nl <- nl_all[size %in% names(native_sizes)]
# the same CPU code in every row
cpu_steps <- c("load", "qc", "hvg", "cluster", "dge")
native_cols <- c(step_order[step_order != "normalise"], "total (no tSNE)", "peak footprint")
native_lab <- setNames(
  fifelse(native_cols %in% cpu_steps, paste(native_cols, "(CPU)"), native_cols),
  native_cols
)

tot <- nl[, .(step = "total (no tSNE)", seconds = sum(seconds[!grepl("^tsne|^cluster_fast", step)])), by = .(column, size)]
fc <- rbind(nl[, .(column, size, step, seconds)], tot)
fc <- merge(
  fc[column != "native CPU"],
  fc[column == "native CPU", .(size, step, ref_s = seconds)],
  by = c("size", "step")
)
fc[, fold := ref_s / seconds]
fc[, lab := sprintf(ifelse(fold >= 10, "%.0fx", "%.1fx"), fold)]
# memory: the label is GPU over CPU footprint; colour as the speed-up, so more memory reads as slower
mem <- unique(nl[, .(column, size, peak_gb)])
mem <- merge(mem[column != "native CPU"], mem[column == "native CPU", .(size, ref_gb = peak_gb)], by = "size")
fc <- rbind(fc[, .(column, size, step, fold, lab)],
            mem[, .(column, size, step = "peak footprint", fold = ref_gb / peak_gb, lab = sprintf("%.1fx", peak_gb / ref_gb))])
fc[, cpu_only := step %in% cpu_steps]
fc[, step := factor(native_lab[step], levels = native_lab)]
fc[, column := factor(sub("native ", "", column), levels = c("MLX", "wgpu"))]
fc[, size_label := factor(native_sizes[size], levels = native_sizes)]
lim <- log2(32)
fc[, text_col := fcase(cpu_only, "cpu", abs(log2(fold)) > 2, "light", default = "dark")]

fig5 <- ggplot(fc, aes(step, column)) +
  geom_tile(aes(fill = pmax(pmin(log2(fold), lim), -lim)), colour = surface, linewidth = 0.8) +
  geom_text(aes(label = lab, colour = text_col), size = 3.4, show.legend = FALSE) +
  scale_colour_manual(values = c(dark = ink, light = "#ffffff", cpu = ink_2)) +
  scale_fill_gradientn(
    colours = rev(step_ramp), values = c(0, 0.125, 0.25, 0.375, 0.5, 2 / 3, 5 / 6, 1),
    limits = c(-lim, lim),
    breaks = log2(c(1 / 16, 1 / 4, 1, 4, 16)),
    labels = c("16x slower", "4x slower", "same", "4x faster", "16x faster"),
    name = NULL
  ) +
  facet_wrap(~size_label, ncol = 2) +
  labs(
    title = "Native GPU against native CPU, per step",
    subtitle = "Speed-up of bixverse-gpu 0.7.0 (wgpu, MLX) over the same bixverse-py 0.7.0 pipeline on the CPU, both native on macOS. One repeat each.",
    caption = paste(
      "(CPU): the same CPU code in every row, so these tiles show run-to-run noise. tsne_default builds its kNN on the GPU, its Barnes-Hut optimiser stays on the CPU.",
      "Peak footprint: GPU over CPU peak (macOS /usr/bin/time -l, whole run), coloured red when the GPU row needs more.",
      "cluster_fast and the tSNE steps are not in the total. M1 Max, 8 threads, Python 3.12.",
      sep = "\n"
    ),
    x = NULL, y = NULL
  ) +
  theme_bench(12) +
  theme(
    panel.grid.major = element_blank(),
    axis.text.x = element_text(angle = 40, hjust = 1),
    legend.key.width = unit(2.2, "cm")
  )

ggsave(file.path(fig_dir, "native_gpu_speedup.png"), fig5, width = 16, height = 8, dpi = 300, bg = surface)
ggsave(file.path(fig_dir, "native_gpu_speedup.pdf"), fig5, width = 16, height = 8, bg = surface)

#### figure 6: native time and memory per size ----------------------------------

native_cols_fill <- c(`native CPU` = "#1F5A8C", `native wgpu` = "#F0805C", `native MLX` = "#9E3B2B")
nr <- nl[, .(
  no_tsne = sum(seconds[!grepl("^tsne|^cluster_fast", step)]),
  peak_gb = peak_gb[1]
), by = .(column, size)]
nr[, size_label := factor(native_sizes[size], levels = native_sizes[c(1, 3, 5, 2, 4, 6)])]
nr[, column := factor(column, levels = rev(names(native_cols_fill)))]

native_bars <- function(x, lab, title) {
  ggplot(nr, aes(y = column)) +
    geom_col(aes(x = .data[[x]], fill = column), width = 0.75) +
    geom_text(aes(x = .data[[x]], label = lab(.data[[x]])), hjust = -0.15, size = 3.6, colour = ink) +
    scale_x_continuous(expand = expansion(mult = c(0, 0.3))) +
    facet_wrap(~size_label, nrow = 1, scales = "free_x") +
    labs(title = title, x = NULL, y = NULL)
}

fig6 <- (native_bars("no_tsne", function(v) sprintf("%.0f s", v), "Without tSNE (s)") /
  native_bars("peak_gb", function(v) sprintf("%.1f", v), "Peak footprint (GB)")) +
  plot_layout(guides = "collect") +
  plot_annotation(
    title = "Native bixverse-py: CPU against GPU, time and memory",
    subtitle = "Same pipeline and parameters, native on macOS (M1 Max, 8 threads, Python 3.12). One repeat per run.",
    caption = paste(
      "Peak footprint from /usr/bin/time -l over the whole run, tSNE included; no memory cap, so it does not compare with the Docker figures.",
      sep = "\n"
    ),
    theme = theme_bench(14)
  ) &
  scale_fill_manual(values = native_cols_fill, breaks = names(native_cols_fill), name = NULL) &
  theme_bench(14) &
  theme(panel.grid.major.y = element_blank(), legend.position = "bottom")

ggsave(file.path(fig_dir, "native_scaling.png"), fig6, width = 16, height = 8, dpi = 300, bg = surface)
ggsave(file.path(fig_dir, "native_scaling.pdf"), fig6, width = 16, height = 8, bg = surface)

#### figure 7: Parse 10M in Docker ----------------------------------------------

labels_10m <- c(parse_10m = "Parse 10M PBMC (9,284,886 cells)")
cap_10m <- 46
# column in results_long.csv -> result folder
dirs_10m <- c(
  `bixverse-py h5ad` = "bixverse_py_h5ad", `CyteArc h5ad` = "cytearc_h5ad_4h",
  `Scanpy dask zarr` = "scanpy_dask_zarr", `Seurat BPCells` = "seurat_bpcells_h5ad_4h",
  `brisc h5ad` = "brisc_h5ad"
)
names_10m <- c(
  `bixverse-py h5ad` = "bixverse-py", `CyteArc h5ad` = "CyteArc",
  `Scanpy dask zarr` = "Scanpy dask", `Seurat BPCells` = "Seurat + BPCells", `brisc h5ad` = "brisc"
)
step_names <- c(
  load = "load", qc = "QC", normalise = "normalise", hvg = "HVG", pca = "PCA", harmony = "Harmony",
  knn_snn = "kNN", cluster = "Leiden", cluster_fast = "fast clust.", umap = "UMAP", dge = "DGE"
)

for (m in names(metric_title)) {
  step_heatmap(
    labels_10m, paste0(metric_title[[m]], ": ", labels_10m), paste0(metric_file[[m]], "_parse_10m"),
    height = 8.5, width = 11, base_size = 14, text_size = 4, metric = m,
    caption = paste(
      "Docker, 8 cores, 46 GiB cap without swap. One run each. CyteArc and Seurat had 4 h per step, the rest 60 min.",
      "Grey: n/a (step not in that framework), OOM or error where the run died, - not reached.",
      if (m == "time") {
        "Dask defers normalisation to later steps. cluster_fast is not in the total. No tSNE at this size."
      } else {
        "GB is GiB here. Steps under ~1 s read the sample nearest their midpoint. No tSNE at this size."
      },
      sep = "\n"
    )
  )
}

fmt_dur <- function(s) fifelse(s < 5400, sprintf("%.0f min", s / 60), sprintf("%.1f h", s / 3600))

# seconds since the first step started, up to the last memory sample
trace_10m <- rbindlist(lapply(names(dirs_10m), function(col) {
  d <- file.path("results/parse_10m", dirs_10m[[col]])
  mem <- fread(file.path(d, "mem.csv"))
  steps <- fread(file.path(d, "steps.csv"))
  t0 <- if (nrow(steps)) steps$start[1] else mem$t[1]
  mem[t >= t0, .(column = col, s = t - t0, gb = (as.numeric(anon_bytes) + shmem_bytes) / 1024^3)]
}))
steps_10m <- rbindlist(lapply(names(dirs_10m), function(col) {
  steps <- fread(file.path("results/parse_10m", dirs_10m[[col]], "steps.csv"))
  if (!nrow(steps)) return(NULL)
  steps[, .(column = col, step, from = start - start[1], to = end - start[1])]
}))
sum_10m <- dt_all[size == "parse_10m", .(
  family = family_of(column[1]),
  died = if (any(status != "ok")) step[status != "ok"][1] else NA_character_,
  how = if (any(status != "ok")) status[status != "ok"][1] else NA_character_,
  total = sum(seconds[step != "cluster_fast"], na.rm = TRUE),
  peak_gb = peak_gb[1]
), by = column]
sum_10m <- merge(sum_10m, trace_10m[, .(elapsed = max(s)), by = column], by = "column")
# a run that died shows the time to its death, a finished one its total
sum_10m[, shown := fifelse(is.na(died), total, elapsed)]
sum_10m[, reason := fifelse(how == "OOM", "out of memory", "crashed")]
sum_10m[, time_lab := fifelse(
  is.na(died), fmt_dur(shown), paste0(reason, " in ", step_names[died], " after ", fmt_dur(shown))
)]
sum_10m[, mem_lab := paste0(sprintf("%.1f", peak_gb), fifelse(is.na(died), "", ", died"))]
sum_10m[, name := factor(names_10m[column], levels = rev(names_10m))]

bars_10m <- function(x, lab, title) {
  ggplot(sum_10m, aes(y = name)) +
    geom_col(aes(x = .data[[x]], fill = family, alpha = is.na(died)), width = 0.62) +
    scale_fill_manual(values = family_cols, guide = "none") +
    scale_alpha_manual(values = c(`TRUE` = 1, `FALSE` = 0.4), guide = "none") +
    labs(title = title, x = NULL, y = NULL) +
    theme_bench(14) +
    theme(panel.grid.major.y = element_blank(), plot.title.position = "panel")
}
p_time <- bars_10m("shown", "time_lab", "Wall time (hours)") +
  geom_text(aes(x = shown, label = time_lab), hjust = 0, nudge_x = 250, size = 4.2, colour = ink) +
  scale_x_continuous(
    breaks = 3600 * 0:6, labels = 0:6, limits = c(0, 3600 * 8.4), expand = expansion(mult = 0)
  )
p_mem <- bars_10m("peak_gb", "mem_lab", "Peak memory (GiB); dotted: the 46 GiB cap") +
  geom_vline(xintercept = cap_10m, linetype = "dotted", colour = ink_2) +
  geom_text(
    aes(x = peak_gb, label = mem_lab, hjust = fifelse(peak_gb > 35, 1.08, -0.12)),
    size = 4.2, colour = ink
  ) +
  scale_x_continuous(breaks = c(0, 10, 20, 30, 40), limits = c(0, 48), expand = expansion(mult = 0)) +
  theme(axis.text.y = element_blank())
fig7 <- p_time + p_mem + plot_layout(widths = c(1.5, 1)) +
  plot_annotation(
    title = "Parse 10M PBMC: who gets through 9.3 million cells",
    subtitle = "Load to UMAP in Docker with 8 cores and 46 GiB. Solid bars finished, pale bars died.",
    caption = paste(
      "One run each. CyteArc and Seurat had 4 h per step, the rest 60 min. bixverse-py's total leaves out cluster_fast (2 min).",
      "Scanpy reads a Zarr store converted beforehand, which is not timed; the others read the gzipped h5ad. Peak of a run that died: up to its death.",
      sep = "\n"
    ),
    theme = theme_bench(14)
  )
ggsave(file.path(fig_dir, "parse_10m_overview.png"), fig7, width = 14, height = 5.6, dpi = 300, bg = surface)
ggsave(file.path(fig_dir, "parse_10m_overview.pdf"), fig7, width = 14, height = 5.6, bg = surface)

#### figure 8: Parse 10M memory over the run ------------------------------------

mem_panel <- function(col) {
  tr <- trace_10m[column == col]
  span <- max(tr$s)
  # peak per bin, so thinning the 1 s samples keeps the spikes
  tr <- tr[, .(gb = max(gb)), by = .(s = floor(s / span * 1500) / 1500 * span)]
  st <- steps_10m[column == col]
  info <- sum_10m[column == col]
  if (!is.na(info$died)) st <- rbind(st, data.table(column = col, step = info$died, from = max(st$to), to = span))
  st[, band := seq_len(.N) %% 2 == 0]
  unit_s <- if (span > 5400) 3600 else 60
  fill <- family_cols[[info$family]]
  p <- ggplot(tr) +
    geom_rect(data = st[band == TRUE], aes(xmin = from, xmax = to), ymin = -Inf, ymax = Inf, fill = grid_col, alpha = 0.55) +
    geom_area(aes(s, gb), fill = fill, alpha = 0.25) +
    geom_line(aes(s, gb), colour = fill, linewidth = 0.6) +
    geom_hline(yintercept = cap_10m, linetype = "dotted", colour = ink_2) +
    geom_text(
      data = st[(to - from) / span > 0.01 + 0.0105 * nchar(step_names[step])], aes((from + to) / 2, 51, label = step_names[step]),
      size = 3.2, colour = ink_2
    ) +
    scale_x_continuous(labels = function(v) v / unit_s, breaks = seq(0, span, if (unit_s == 60) 300 else 3600), limits = c(0, span),
                       expand = expansion(mult = c(0, 0.02))) +
    scale_y_continuous(breaks = c(0, 20, 40), limits = c(0, 54), expand = expansion(mult = 0)) +
    labs(
      title = names_10m[[col]],
      subtitle = if (!is.na(info$died)) info$time_lab else {
        paste0("finished in ", fmt_dur(span), if (info$family == "bixverse-py") ", fast clustering included")
      },
      x = if (unit_s == 60) "minutes" else "hours", y = "GiB"
    ) +
    theme_bench(13) +
    theme(panel.grid.major.x = element_blank())
  if (!is.na(info$died)) {
    # the last samples can fall after the kill
    p <- p + geom_point(data = tr[which.max(gb)], aes(s, gb), shape = 4, size = 3.5, stroke = 1.3, colour = ink)
  }
  p
}
fig8 <- wrap_plots(lapply(c("bixverse-py h5ad", "CyteArc h5ad", "Scanpy dask zarr", "Seurat BPCells"), mem_panel), ncol = 2) +
  plot_annotation(
    title = "Parse 10M PBMC: memory over the run",
    subtitle = "Each panel has its own time axis. Dotted: the 46 GiB cap. Cross: the run was killed.",
    caption = "cgroup anon plus shared memory, sampled once a second, without the page cache. Bands are steps; the short ones are not labelled. brisc died at load, not shown.",
    theme = theme_bench(14)
  )
ggsave(file.path(fig_dir, "parse_10m_memory.png"), fig8, width = 14, height = 8.5, dpi = 300, bg = surface)
ggsave(file.path(fig_dir, "parse_10m_memory.pdf"), fig8, width = 14, height = 8.5, bg = surface)

#### figure 9: Parse 10M natively, CPU against GPU ------------------------------

n10 <- nl_all[size == "parse_10m"]
n10[, column := factor(column, levels = names(native_cols_fill))]
n10[, name := factor(step_names[step], levels = rev(step_names))]
n10_sum <- n10[, .(total = sum(seconds[step != "cluster_fast"]) / 60, peak_gb = peak_gb[1]), by = column]

p_steps <- ggplot(n10, aes(seconds, name, fill = column)) +
  geom_col(position = position_dodge2(width = 0.8, reverse = TRUE, padding = 0.12), width = 0.8) +
  geom_text(
    aes(label = sprintf("%.0f", seconds)),
    position = position_dodge2(width = 0.8, reverse = TRUE), hjust = -0.25, size = 3.4, colour = ink
  ) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.08))) +
  labs(title = "Seconds per step", x = NULL, y = NULL)
n10_bars <- function(x, fmt, title) {
  ggplot(n10_sum, aes(.data[[x]], factor(column, levels = rev(levels(column))), fill = column)) +
    geom_col(width = 0.7) +
    geom_text(aes(label = sprintf(fmt, .data[[x]])), hjust = -0.15, size = 4.2, colour = ink) +
    scale_x_continuous(expand = expansion(mult = c(0, 0.22))) +
    scale_y_discrete(labels = function(v) sub("native ", "", v)) +
    labs(title = title, x = NULL, y = NULL)
}
fig9 <- (p_steps | (n10_bars("total", "%.1f min", "Total (minutes)") / n10_bars("peak_gb", "%.1f", "Peak footprint (GiB)"))) +
  plot_layout(widths = c(1.5, 1), guides = "collect") +
  plot_annotation(
    title = "Parse 10M PBMC natively: bixverse-py on the CPU against the GPU",
    subtitle = "9,284,886 cells after QC, from the gzipped h5ad. M1 Max, 64 GB, 8 threads, no memory cap. One run each.",
    caption = paste(
      "Load, QC, HVG, Leiden and DGE run the same CPU code in all three. UMAP runs on wgpu in the MLX row too. fast clust. is not in the total.",
      "Peak footprint from /usr/bin/time -l: another metric than the Docker figures, so they don't compare.",
      sep = "\n"
    ),
    theme = theme_bench(14)
  ) &
  scale_fill_manual(values = native_cols_fill, labels = function(v) sub("native ", "", v), name = NULL) &
  theme_bench(14) &
  theme(panel.grid.major.y = element_blank(), legend.position = "bottom")
ggsave(file.path(fig_dir, "parse_10m_native.png"), fig9, width = 14, height = 8.5, dpi = 300, bg = surface)
ggsave(file.path(fig_dir, "parse_10m_native.pdf"), fig9, width = 14, height = 8.5, bg = surface)
