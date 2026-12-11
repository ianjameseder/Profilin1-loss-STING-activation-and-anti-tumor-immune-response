# invagination_coverage.R
# Percent of each inner nucleus area covered by its invaginations.
# Input: CellProfiler per-object CSVs. Output: one row per nucleus.
# Base R only, no packages needed.

# ---- settings ----------------------------------------------------------
nuclei_file <- "Invaginations_InnerNuclei.csv"
invag_file  <- "Invaginations_Invaginations.csv"
out_file    <- "invagination_coverage.csv"

# ---- load --------------------------------------------------------------
nuc <- read.csv(nuclei_file, stringsAsFactors = FALSE)
inv <- read.csv(invag_file,  stringsAsFactors = FALSE)

# Drop any invaginations not assigned to a nucleus (Parent_InnerNuclei == 0)
inv <- inv[inv$Parent_InnerNuclei > 0, ]
# 
# ---- merge invaginations per nucleus -----------------------------------
# Objects are separate segmented regions, so "merging" = summing their areas.
# Group by image as well as parent, since object numbers restart each image.
merged <- aggregate(
  AreaShape_Area ~ ImageNumber + Parent_InnerNuclei,
  data = inv,
  FUN  = function(x) c(area = sum(x), n = length(x))
)
merged <- data.frame(
  ImageNumber        = merged$ImageNumber,
  ObjectNumber       = merged$Parent_InnerNuclei,
  InvaginationArea   = merged$AreaShape_Area[, "area"],
  InvaginationCount  = merged$AreaShape_Area[, "n"]
)

# ---- join onto nuclei --------------------------------------------------
res <- merge(
  nuc[, c("ImageNumber", "ObjectNumber", "AreaShape_Area")],
  merged,
  by   = c("ImageNumber", "ObjectNumber"),
  all.x = TRUE          # keep nuclei that have no invaginations
)
names(res)[names(res) == "AreaShape_Area"] <- "NucleusArea"

# Nuclei with no invaginations -> 0
res$InvaginationArea[is.na(res$InvaginationArea)]   <- 0
res$InvaginationCount[is.na(res$InvaginationCount)] <- 0

# ---- percent coverage --------------------------------------------------
res$PercentArea <- 100 * res$InvaginationArea / res$NucleusArea

res <- res[order(res$ImageNumber, res$ObjectNumber), ]
res$PercentArea <- round(res$PercentArea, 2)

# ---- save and summarise ------------------------------------------------
write.csv(res, out_file, row.names = FALSE)

cat("Nuclei:", nrow(res),
    "| with invaginations:", sum(res$InvaginationCount > 0),
    "| without:", sum(res$InvaginationCount == 0), "\n")
cat("Mean percent area:", round(mean(res$PercentArea), 2),
    "| median:", round(median(res$PercentArea), 2),
    "| max:", max(res$PercentArea), "\n")
print(head(res, 10))
