# Reused from supplied 06.06 validation; no Phase II database writes.
project_dir <- normalizePath(getwd(), mustWork = TRUE)
while (!file.exists(file.path(project_dir, "00_metadata", "metadata_analysis.csv"))) {
  parent <- dirname(project_dir)
  if (identical(parent, project_dir)) stop("Project root not found")
  project_dir <- parent
}
metadata_dir <- file.path(project_dir,"00_metadata")
external_drive <- "/Volumes/LabData"
mount_lines <- system2("/sbin/mount", stdout=TRUE)
stopifnot(any(grepl(" on /Volumes/LabData (", mount_lines, fixed=TRUE)))
external_work_dir <- file.path(external_drive, "mytilus_methylation_analysis")
stopifnot(dir.exists(external_work_dir), file.access(external_work_dir, 2)==0)
analysis_dir <- external_work_dir
# Fresh downstream namespace; preserve yesterday's data and original raw import.
run_dir <- file.path(analysis_dir, "runs", "2026-12-02_verified")
qc_dir <- file.path(run_dir, "03_quality_control")
tables_dir <- file.path(run_dir, "10_tables", "coverage_qc")
figures_dir <- file.path(run_dir, "09_figures", "coverage_qc")
logs_dir <- file.path(run_dir, "logs")
inventory_dir <- file.path(run_dir, "01_file_inventory")
stopifnot(dir.exists(qc_dir),dir.exists(tables_dir))
raw_db_dir <- file.path(analysis_dir,"02_methylkit_objects","raw_cov1")
raw_object_file <- file.path(raw_db_dir,"methyl_raw_cov1.rds")
raw_file <- raw_object_file
filtered_root <- file.path(run_dir,"04_filtered_data_verified")
stopifnot(startsWith(normalizePath(tempdir(), mustWork=TRUE), paste0(normalizePath(external_drive, mustWork=TRUE), "/")))
cat("Analytical outputs:",run_dir,"\nR temporary directory:",tempdir(),"\n")

library(methylKit)
library(data.table)
library(Rsamtools)
library(ggplot2)

metadata <- read.csv(file.path(metadata_dir, "metadata_analysis.csv"), stringsAsFactors=FALSE)
stopifnot(nrow(metadata)==24L, !anyNA(metadata$sample_code), !anyDuplicated(metadata$sample_code),
          !anyNA(metadata$site_name), !anyNA(metadata$treatment), all(metadata$treatment %in% 0:1),
          all(metadata$pah_group %in% c("High", "Low")),
          all(metadata$treatment == ifelse(metadata$pah_group=="High", 1L, 0L)),
          length(unique(metadata$site_name))==6L, all(table(metadata$site_name)==4L),
          all(table(metadata$treatment)==12L))
stopifnot(all(tapply(metadata$treatment, metadata$site_name, function(x) length(unique(x)))==1L))
source(file.path(project_dir,"scripts","phase2_verified_helpers.R"))
stopifnot(is.function(fingerprints_match), is.function(source_fingerprint))

# --------------------------------------------------
# Validate coverage characterization checkpoint
# --------------------------------------------------

coverage_checkpoint <- readRDS(
  file.path(qc_dir, "coverage_source_checkpoint.rds")
)

current_source <- source_fingerprint(
  metadata$path_cov_raw
)

current_histogram <- source_fingerprint(
  file.path(qc_dir, "coverage_depth_frequencies.csv")
)

stopifnot(
  "Source coverage fingerprint mismatch" =
    fingerprints_match(
      coverage_checkpoint$source,
      current_source
    )
)

message("PASS: Source coverage fingerprints match.")

stopifnot(
  "Coverage histogram fingerprint mismatch" =
    fingerprints_match(
      coverage_checkpoint$histogram,
      current_histogram
    )
)

message("PASS: Coverage histogram fingerprint matches.")

# Import validated histogram

h <- fread(
  file.path(qc_dir, "coverage_depth_frequencies.csv")
)

# Validate histogram contents

stopifnot(
  all(c("sample_code", "depth", "n",
        "methylated", "sum_fraction") %in% names(h)),
  setequal(h$sample_code, metadata$sample_code),
  !anyDuplicated(h[, .(sample_code, depth)]),
  all(is.finite(h$depth)),
  all(h$depth >= 1 & h$depth == floor(h$depth)),
  all(is.finite(h$n)),
  all(h$n > 0 & h$n == floor(h$n)),
  all(is.finite(h$methylated)),
  all(h$methylated >= 0 &
        h$methylated <= as.numeric(h$depth) * as.numeric(h$n)),
  all(is.finite(h$sum_fraction)),
  all(h$sum_fraction >= 0 &
        h$sum_fraction <= h$n + 1e-8)
)

message("PASS: Coverage histogram contents validated.")
message("PASS: 06.02 coverage checkpoint validated.")


scenarios <- data.table(minimum_coverage=c(3L,5L,10L,5L),
                        policy=c(rep("no_upper_cap",3),"max100"),
                        scenario=c("3x uncapped","5x uncapped","10x uncapped","5-100x"))
raw_obj <- readRDS(raw_file)
raw_fp <- fingerprint(check_raw(raw_obj,dirname(raw_file)))
rm(raw_obj)
paths <- character()
united_files <- character()
results <- lapply(seq_len(nrow(scenarios)), function(i) {
  k <- scenarios$minimum_coverage[i]
  policy <- scenarios$policy[i]
  label <- scenarios$scenario[i]
  upper_cap <- if(policy=="max100") 100L else NULL
  manifest <- fread(file.path(tables_dir,paste0("filtered_manifest_",policy,".csv")))
  z <- manifest[minimum_coverage==k]
  stopifnot(nrow(z)==24L, setequal(z$sample_code,metadata$sample_code),
            !anyDuplicated(z$sample_code), !anyDuplicated(z$database_path),
            all(z$policy==policy), all(z$retained_records==z$expected_records),
            length(unique(z$object_file))==1L)
  p <- file.path(filtered_root,paste0("cov",k),policy,"united_screen","methyl_united_screen.rds")
  uc <- readRDS(p)
  fc <- readRDS(unique(z$object_file))
  fp <- check_raw(fc$object,file.path(filtered_root,paste0("cov",k),policy,"filtered"))
  path <- inside(getDBPath(uc$object),dirname(p)); check_index(path)
  stopifnot(fc$settings$minimum_coverage==k, fc$settings$policy==policy,
            identical(fc$settings$upper_cap,upper_cap),
            fingerprints_match(fc$source_fingerprint,raw_fp),
            identical(fp,z[match(metadata$sample_code,sample_code),database_path]),
            uc$minimum_coverage==k, uc$policy==policy,
            fingerprints_match(fingerprint(path),uc$fingerprint),
            fingerprints_match(fingerprint(fp),fc$fingerprint),
            fingerprints_match(uc$input_fingerprint,fc$fingerprint),
            inherits(uc$object,"methylBaseDB"),
            identical(as.character(unlist(getSampleID(uc$object))),as.character(metadata$sample_code)),
            identical(as.integer(getTreatment(uc$object)),as.integer(metadata$treatment)))
  paths <<- c(paths,path)
  united_files <<- c(united_files,p)
  a <- readRDS(file.path(tables_dir,paste0("audit_cov",k,"_",policy,".rds")))
  stopifnot(identical(unname(a$united_checkpoint),p),
            fingerprints_match(a$fingerprint,uc$fingerprint),
            identical(as.data.frame(a$rules),
                      as.data.frame(CJ(min_per_group=c(1L,3L,6L,9L,12L),min_per_site=0:4))))
  expected <- z[match(metadata$sample_code,sample_code),retained_records]
  stopifnot(identical(as.character(a$result$sample$sample_code),as.character(metadata$sample_code)),
            all(a$result$sample$positions<=expected))
  lapply(a$result,function(tab) {
    tab <- copy(tab)
    tab[, `:=`(policy=policy, scenario=label)]
    tab
  })
})
stopifnot(!anyDuplicated(paths))
combine <- function(nm) rbindlist(lapply(results,`[[`,nm))
rule_summary <- combine("rules"); site_summary <- combine("site"); group_summary <- combine("group")
site_number <- combine("sites"); sample_summary <- combine("sample"); pair_summary <- combine("pair")
# Check depth nesting only within the uncapped family.
check <- rule_summary[policy=="no_upper_cap"][order(minimum_coverage),
  .(nested_counts=all(diff(eligible_positions)<=0),all_equal=uniqueN(eligible_positions)==1L),
  by=.(min_per_group,min_per_site)]
stopifnot(all(check$nested_counts))
if(all(check$all_equal)) warning("All uncapped representation counts are equal; investigate before selecting a branch.")
stopifnot(all(sample_summary[policy=="no_upper_cap"][order(minimum_coverage),
  .(ok=all(diff(positions)<=0)),by=sample_code]$ok))
# Capped 5x must not exceed the uncapped 5x under the same rule.
cap_check <- merge(
  rule_summary[scenario=="5x uncapped",.(min_per_group,min_per_site,uncapped=eligible_positions)],
  rule_summary[scenario=="5-100x",.(min_per_group,min_per_site,capped=eligible_positions)],
  by=c("min_per_group","min_per_site"))
stopifnot(nrow(cap_check)==25L,all(cap_check$capped<=cap_check$uncapped))
cap_check[, positions_removed:=uncapped-capped]
cap_check[, pct_removed:=ifelse(uncapped>0,100*positions_removed/uncapped,NA_real_)]
sample_cap_check <- merge(sample_summary[scenario=="5x uncapped",.(sample_code,uncapped=positions)],
                          sample_summary[scenario=="5-100x",.(sample_code,capped=positions)],by="sample_code")
stopifnot(nrow(sample_cap_check)==24L,all(sample_cap_check$capped<=sample_cap_check$uncapped))
print(check); print(cap_check)
policy <- "four_scenarios"
thresholds <- scenarios$minimum_coverage
for(nm in c("rule_summary","site_summary","group_summary","site_number","sample_summary","pair_summary")) {
  tab <- get(nm)
  tab[,scenario:=factor(scenario,levels=scenarios$scenario)]
  assign(nm,tab)
}

