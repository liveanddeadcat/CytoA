# load packages
library(tidyverse)
library(CytoExploreR)
library(flowCore)
library(flowWorkspace)
library(DataExplorer)

# set the path and load files
fcs_dir  = "./fcs"

gs <- cyto_setup(fcs_dir,
                 gatingTemplate = "ols_bc_gating.csv")

# build the data transformer
trans <- cyto_transformer_logicle(gs)
trans <- trans[-match(c("FOXP3_unmixed_PEef610_unmixed_c"), names(trans))]
trans
foxp3_logicle <- cyto_transformer_logicle(gs,
                                          channels = "FOXP3_unmixed_PEef610_unmixed_c",
                                          widthBasis=-1e3)
trans <- cyto_transformer_combine(trans, foxp3_logicle)
trans


# transform the data
gs <- cyto_transform(gs, trans = trans)


# gating
cyto_gate_draw(gs,
               alias = "Time",
               channels = c("Time","SSC-A"),
               type = "rectangle",
               gatingTemplate = "ols_bc_gating.csv")

cyto_gate_draw(gs,
               parent = "Time",
               alias = "Cells",
               channels = c("FSC-A","SSC-A"),
               type = "polygon",
               gatingTemplate = "ols_bc_gating.csv")

cyto_gate_draw(gs,
               parent = "Cells",
               alias = "Single Cells",
               channels = c("FSC-A","FSC-H"),
               type = "polygon",
               gatingTemplate = "ols_bc_gating.csv")

cyto_gate_draw(gs,
               parent = "Single Cells",
               alias = "AFlowCD45high",
               channels = c("AF","CD45 RB780_unmixed_b"),
               type = "polygon",
               gatingTemplate = "ols_bc_gating.csv")

cyto_gate_edit(gs,
               parent = "AFlowCD45high",
               alias = "Live",
               channels = c("LD FVS440_unmixed_c","FSC-A"),
               type = "polygon",
               gatingTemplate = "ols_bc_gating.csv")

cyto_gate_edit(gs,
               parent = "Live",
               alias = "CD3+HLADRlow",
               channels = c("CD3 NFB610_unmixed_b","HLADR BV605_unmixed_c"),
               type = "polygon",
               gatingTemplate = "ols_bc_gating.csv")


cyto_gate_edit(gs,
               parent = "CD3+HLADRlow",
               alias = "T cells",
               channels = c("FSC-A","SSC-A"),
               type = "polygon",
               gatingTemplate = "ols_bc_gating.csv")


cyto_gate_draw(gs,
               parent = "T cells",
               alias = "CD4+ T cells",
               channels = c("CD4_unmixed_BUV805_unmixed_c","CD8_unmixed_BUV496_unmixed_c"),
               type = "polygon",
               gatingTemplate = "ols_bc_gating.csv")


cyto_gate_draw(gs,
               parent = "CD4+ T cells",
               alias = "FOXP3+CD4+",
               channels = c("FOXP3","TIGIT"),
               type = "polygon",
               gatingTemplate = "ols_bc_gating.csv")

# plots
cyto_plot_gating_scheme(gs)

cyto_plot(gs, 
          parent = "Single Cells",
          alias = "AFlowCD45high",
          channels = c("AF","CD45 RB780_unmixed_b"),
          label = FALSE,
          border_line_width = 0.7,
          gate_line_col = "black",
          gate_line_width = 3,
          axes_text_font = 1,
          xlim = c(-1e5, 1e6),
          ylim= c(-1e5, 1e6))

cyto_plot(gs, 
          parent = "AFlowCD45high",
          alias = "Live",
          channels = c("LD","FSC-A"),
          label = FALSE,
          border_line_width = 0.7,
          gate_line_col = "black",
          gate_line_width = 3,
          axes_text_font = 1)


cyto_plot(gs, 
          parent = "Live",
          alias = "CD3+HLADRlow",
          channels = c("CD3 NFB610_unmixed_b","HLADR BV605_unmixed_c"),
          label = FALSE,
          border_line_width = 0.7,
          gate_line_col = "black",
          gate_line_width = 3,
          axes_text_font = 1)

cyto_plot(gs, 
          alias = "T cells",
          parent = "CD3+HLADRlow",
          channels = c("FSC-A", "SSC-A"),
          border_line_width = 0.7,
          gate_line_col = "black",
          gate_line_width = 3,
          axes_text_font = 1)

cyto_plot(gs, 
          parent = "T cells",
          alias = "CD3+HLADRlow",
          channels = c("CD8_unmixed_BUV496_unmixed_c", "CD39 BV480_unmixed_c"),
          label = FALSE,
          border_line_width = 0.7,
          gate_line_col = "black",
          gate_line_width = 3,
          axes_text_font = 1)


cyto_plot(gs, 
          parent = "T cells",
          alias = "CD4+ T cells",
          channels = c("CD4","CD8_unmixed_BUV496_unmixed_c"),
          border_line_width = 0.7,
          axes_text_font = 1,
          gate_line_col = "black",
          gate_line_width = 3,
         ylim = c(-1e4, 1e6))





cyto_plot(gs, 
          parent = "CD4+ T cells",
          channels = c("CD69 BB700_unmixed_c", "PD1 BV711_unmixed_c"),
          border_line_width = 0.7,
          axes_text_font = 1)

cyto_plot(gs, 
          parent = "CD4+ T cells",
          channels = c("HLADR BV605_unmixed_c", "CD161 BUV615_unmixed_b"),
          border_line_width = 0.7,
          axes_text_font = 1,
          ylim = c(-1e4, 1e6))


cyto_plot(gs, 
          parent = "CD4+ T cells",
          channels = c("CTLA4 BB515_unmixed_b", "CD103 APC_unmixed_c"),
          border_line_width = 0.7,
          axes_text_font = 1)
          #ylim = c(-1e4, 1e6))

cyto_plot(gs, 
          parent = "CD4+ T cells",
          channels = c("FOXP3", "TIGIT"),
          border_line_width = 0.7,
          axes_text_size = 1,
          xlim = c(-1e4, 1e6))

cyto_plot(gs, 
          parent = "CD4+ T cells",
          channels = c("CTLA4 BB515_unmixed_b", "CD103 APC_unmixed_c"),
          border_line_width = 0.7,
          axes_text_size = 1)



cyto_plot(gs, 
          parent = "CD4+ T cells",
          channels = c("CD127", "TIGIT"),
          border_line_width = 0.7,
          axes_text_size = 1,
          ylim = c(-1e4, 1e6))


cyto_gate_draw(gs,
               parent = "CD4+ T cells",
               alias = "CD69+",
               channels = c("CD69","PD1"),
               type = "polygon",
               gatingTemplate = "ols_bc_gating.csv")


# # Save gated CD4+ T cell data
cd4_t <- cyto_extract(gs, "CD4+ T cells")

# convert to flowframe
cd4_t_ff <- cyto_convert(gs, parent ="CD4+ T cells", return = "flowFrame",
                         inverse.transform = FALSE)
# save expression data
cd4_df <- exprs(cd4_t_ff)
colnames(as.data.frame(cd4_df))

#### NxN plot on CD4 T cells #######

marker_cols <- colnames(cd4_df)[8:29]

# Make a customised function for plot streamline
custom_bin_plot <- function(data, mapping, ...) {
  ggplot(data = data, mapping = mapping) +
    geom_bin_2d(bins = 50) +
    scale_fill_gradientn(colours = c("blue", "yellow", "red")) +
    theme_minimal()
}

p <- ggpairs(
  as.data.frame(cd4_df),
  columns = marker_cols,
  lower = list(continuous = custom_bin_plot),
  diag = list(continuous = wrap("densityDiag", alpha = 0.4)),
  upper = list(continuous = wrap("cor", size = 3))
)
ggsave("./plots/CD4_nxn.png",p, width=25, height=25,unit="in")


# 
# # Save full gating scheme as a PDF
# cyto_plot_gating_scheme(gs,
#                         back_gate = FALSE,
#                         gate_track = FALSE,
#                         save_plot = TRUE,
#                         export = "ols_unmixed_Gating-Strategy.pdf")

# Save the gating set object
cyto_save(gs, save_as = "20260528_ols_lymphAF_vagUM105")
# read the saved gs.
gs <- cyto_load(path="20260528_ols_lymphAF_vagUM105")

# 20260425 Look at the values
cd4_df <- as.data.frame(cd4_df)
summary(cd4_df)

plot_histogram(cd4_df)


sessionInfo()
