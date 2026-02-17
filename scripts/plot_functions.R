library(Seurat)
library(ggplot2)
library(gt)
library(patchwork)
library(dplyr)
library(tidyr)
library(reshape2)
library(RColorBrewer)
library(scales)
plot_summary_table <- function(plot_df, project_labels, assay, cell_ids, color = FALSE) {
    plot_df <- as.data.frame(t(data_merged_deconvolved@assays[[assay]]$data[cell_ids,]))
    plot_df$project_name <- data_merged_deconvolved$project_names
    plot_df <- reshape2::melt(plot_df)
    colnames(plot_df) <- c("project_name","celltype","value")
    plot_df$celltype <- factor(plot_df$celltype,levels=sort(names(table(plot_df$celltype))))
    plot_df_normalized <- plot_df %>%
    group_by(project_name) %>%
    mutate(total = sum(value),
            normalized_value = value / total) %>%
    ungroup()

    # Table for publication
    summary_table <- plot_df_normalized %>%
    group_by(project_name, celltype) %>%
    summarise(
        Mean = mean(value)*100,
        SD = sd(value)*100,
        .groups = "drop"
    )%>%
    mutate(Mean_SD = sprintf("%.1f%% ± %.1f", Mean, SD))
    summary_table <- summary_table[,-c(3,4)]
    summary_table_wide <- summary_table %>%
    pivot_wider(names_from = project_name, values_from = Mean_SD)
    colnames(summary_table_wide) <- c("celltype", project_labels)

    gt_table <- summary_table_wide %>%
    gt() %>%
    tab_header(title = "Percentage of cell type per spot by condition") %>%
    cols_label(celltype = "Cell Types") %>%
    tab_options(
        table.font.names = "Times New Roman",
        heading.align = "center") %>% 
    tab_footnote(footnote="Mean ± SD ")

    if (color) {
    gt_table_color <- gt_table %>% 
    # Style the title row (tab_header)
    tab_style(
        style = cell_fill(color = "gray90"), # Light gray background for the title row
        locations = cells_title(groups = "title")
    ) %>%
    tab_style(
        style = cell_fill(color = "gray90"), # Light gray background for the title row
        locations = cells_column_labels(columns = "celltype")
    ) %>%
    tab_style(
        style = cell_fill(color = "gray90"), # Light gray background for the title row
        locations = cells_body(columns = "celltype")
    ) %>%
    # Style the second row (project names) with different colors
    tab_style(
        style = cell_fill(color = "#F8766D"), # Light blue for the first project name
        locations = cells_column_labels(columns = `Saline WT`)
    ) %>%
    tab_style(
        style = cell_fill(color = "#00BFC4"), # Light green for the second project name
        locations = cells_column_labels(columns = `Saline KO`)
    ) %>%
    tab_style(
        style = cell_fill(color = "#7CAE00"), # Light pink for the third project name
        locations = cells_column_labels(columns = `AngII/PE WT`)
    ) %>%
    tab_style(
        style = cell_fill(color = "#C77CFF"), # Light yellow for the fourth project name
        locations = cells_column_labels(columns = `AngII/PE KO`)
    )
    return(gt_table_color)
    } else {
        return(gt_table)
    }
}
