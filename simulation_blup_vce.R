rm(list = ls())

library(AlphaSimR)
library(dplyr)
library(ggplot2)
library(tidyr)

#---------------------------------------------------------------------------------------------------
# Basic parameter value (mu, sex_diff, and sd value's source are mentioned in the parameter's.md section)
#---------------------------------------------------------------------------------------------------
nMale = 20
nFemale = 200
noOffspring = 4

mu = 26.47
sex_diff = 5.47
sd_p = 11.63
Vp = sd_p^2

h2 = 0.30
c2 = 0.10

Va = Vp * h2
Vc = Vp * c2
Ve = Vp - Va - Vc

n_reps = 20

#-------------------------------
# BLUP output folder creation
#-------------------------------

blup_folder_directory = "B:/my project/blup_selection_output"
dir.create(blup_folder_directory, showWarnings = FALSE, recursive = TRUE)



#-----------------------------------------------------
# Function of making random gen
#-----------------------------------------------------

makenextgen = function(pop, SP) {
  males = which(isMale(pop))
  females = which(isFemale(pop))
  
  slcmaleidx = sample(males, nMale, replace = FALSE)
  slcfemaleidx = sample(females, nFemale, replace = FALSE)
  
  slcmale = pop[slcmaleidx]
  slcfemale = pop[slcfemaleidx]
  
  crsplan = cbind(1:nFemale, rep(1:nMale, each = 10))
  
  offspring = makeCross2(
    females = slcfemale, males = slcmale, crossPlan = crsplan,
    nProgeny = noOffspring, simParam = SP
  )
  return(offspring)
}

#-----------------------------------------------------
# Function to make phenotype with CEE
#-----------------------------------------------------
makepheno = function(pop, mu = 26.47, sex_diff = 5.47) {
  n = pop@nInd
  A = gv(pop)[, 1]
  damid = pop@mother
  dams = unique(damid)
  
  c_dam = rnorm(length(dams), mean = 0, sd = sqrt(Vc))
  C = c_dam[match(damid, dams)]
  E = rnorm(n, mean = 0, sd = sqrt(Ve))
  
  sex_eff = ifelse(pop@sex == "M", sex_diff, 0)
  
  ADG = mu + sex_eff + A + C + E
  
  pop@pheno = matrix(data = ADG, ncol = 1)
  colnames(pop@pheno) = "ADG"
  
  return(pop)
}

#--------------------------------------------------------------------------------------
# Function to extract ped, run blup, read ped and renumf90ped, arranging final ebv ranking
#--------------------------------------------------------------------------------------


run_blup_fnc = function(pop, pop_name = NULL, prv_data = NULL, prv_ped = NULL,
                        base_dir = "B:/my project/blup_selection_output",
                        exe_dir = "B:/my project") {
  if (is.null(pop_name)) pop_name = deparse(substitute(pop))
  target_dir = file.path(base_dir, pop_name)
  
  dir.create(target_dir, showWarnings = FALSE, recursive = TRUE)
  
  dat_curr = data.frame(
    ID    = as.numeric(pop@id),
    Dam   = as.numeric(pop@mother),
    Sex   = pop@sex,
    Pheno = pop@pheno[, 1]
  )
  
  ped_curr = data.frame(
    ID   = as.numeric(pop@id),
    Sire = as.numeric(pop@father),
    Dam  = as.numeric(pop@mother)
  )
  
  dat = if (is.null(prv_data)) dat_curr else unique(rbind(prv_data, dat_curr))
  ped = if (is.null(prv_ped))  ped_curr else unique(rbind(prv_ped, ped_curr))
  
  write.table(dat, file = file.path(target_dir, "data.txt"),
              row.names = FALSE, col.names = FALSE, quote = FALSE, sep = " ")
  write.table(ped, file = file.path(target_dir, "pedi.txt"),
              row.names = FALSE, col.names = FALSE, quote = FALSE, sep = " ")
  
  par_lines = c(
    "DATAFILE",
    "data.txt",
    "TRAITS",
    "4",
    "FIELDS_PASSED TO OUTPUT",
    "",
    "WEIGHT(S)",
    "",
    "RESIDUAL_VARIANCE",
    "0.60",
    "EFFECT",
    "3 cross alpha",
    "EFFECT",
    "1 cross alpha",
    "RANDOM",
    "animal",
    "FILE",
    "pedi.txt",
    "FILE_POS",
    "1 2 3 0 0",
    "PED_DEPTH",
    "0",
    "INBREEDING",
    "pedigree",
    "(CO)VARIANCES",
    "0.30",
    "EFFECT",
    "2 cross alpha",
    "RANDOM",
    "diagonal",
    "(CO)VARIANCES",
    "0.10",
    "OPTION sol se"
  )
  
  
  writeLines(par_lines, con = file.path(target_dir, "renum.par"))
  
  exe_files = c("renumf90.exe", "blupf90+.exe")
  
  for (exe in exe_files) {
    src_path = file.path(exe_dir, exe)
    dest_path = file.path(target_dir, exe)
    
    if (file.exists(src_path)) {
      file.copy(from = src_path, to = dest_path, overwrite = TRUE)
    } else {
      stop(paste("Error:", src_path, "file not found"))
    }
  }
  
  old_dir = getwd()
  
  setwd(target_dir)
  on.exit(setwd(old_dir), add = TRUE)
  
  system("renumf90.exe", input = "renum.par", show.output.on.console = FALSE)
  system("blupf90+.exe", input = "renf90.par", show.output.on.console = FALSE)
  
  sol = read.table("solutions", skip = 1)
  colnames(sol) = c("trait", "effect", "renum_id", "EBV", "SE")
  
  ped_map = read.table("renadd02.ped")[, c(1, 10)]
  colnames(ped_map) = c("renum_id", "animal_id")
  #----------------------------------------
  # renum.par-e animal effect 2
  #-----------------------------------------
  all_ebv = sol %>%
    filter(effect == 2) %>%
    left_join(ped_map, by = "renum_id")
  
  current_progeny = data.frame(
    animal_id = as.numeric(pop@id),
    sex = pop@sex
  )
  
  progeny_ebv = inner_join(current_progeny, all_ebv, by = "animal_id") %>%
    select(animal_id, sex, EBV, SE)
  
  male_ebv = progeny_ebv %>%
    filter(sex == "M") %>%
    arrange(desc(EBV))
  
  female_ebv = progeny_ebv %>%
    filter(sex == "F") %>%
    arrange(desc(EBV))
  
  return(list(
    male = male_ebv,
    female = female_ebv,
    prv_data = dat,
    prv_ped = ped
  ))
}

#--------------------------------------------------------------------------
# Function to mate EBV ranked animal
#---------------------------------------------------------------------------------
mate_from_ebv = function(pop, ebv_res, SP) {
  top_males = head(ebv_res$male$animal_id, nMale)
  top_females = head(ebv_res$female$animal_id, nFemale)
  
  slcmale = pop[match(top_males, as.numeric(pop@id))]
  slcfemale = pop[match(top_females, as.numeric(pop@id))]
  
  crsplan = cbind(1:nFemale, rep(1:nMale, each = 10))
  
  offspring = makeCross2(
    females = slcfemale, males = slcmale, crossPlan = crsplan,
    nProgeny = noOffspring, simParam = SP
  )
  return(offspring)
}

#-----------------------------------------------------
# 20 Replications of 10-generation simulation (3 rndm + 7 ebv)
#-----------------------------------------------------
all_reps_list = vector("list", n_reps)
set.seed(2026)

for (rep in 1:n_reps) {
  cat("....Running Replication:", rep, "of", n_reps, "....\n")
  
  #---------------------------------------------------
  #creating folder for replication
  #---------------------------------------------------
  rep_dir = file.path(blup_folder_directory, paste0("rep_", rep))
  dir.create(rep_dir, showWarnings = FALSE, recursive = TRUE)
  #---------------------------------------------------
  # creating historical and base population
  #--------------------------------------------------
  Historicalpop = runMacs2(
    nInd = 500, nChr = 10,
    segSites = 1000, histNe = 1000,
    histGen = 1000
  )
  
  SP = SimParam$new(Historicalpop)
  SP$addTraitA(nQtlPerChr = 100, mean = 0, var = Va)
  SP$setSexes("yes_sys")
  
  pop0 = newPop(Historicalpop, simParam = SP)
  
  pops = vector("list", 11) 
  pops[[1]] = makepheno(pop0, mu = mu, sex_diff = sex_diff) 
  
  prv_data = NULL
  prv_ped  = NULL
  
  summary_df = data.frame(
    Replicate = rep,
    Generation = 0:10,
    Mating_Type = c("Base", rep("Random", 3), rep("EBV_Selection", 7)),
    Mean_Phenotypic_ADG = NA_real_,
    Gain_From_Previous_Gen = NA_real_
  )
  #--------------
  # Gen 0
  #--------------------
  summary_df$Mean_Phenotypic_ADG[1] = mean(pops[[1]]@pheno[, 1])
  summary_df$Gain_From_Previous_Gen[1] = 0
  #--------------------------------------------
  # First 3 generations of random mating
  #-----------------------------------------------------
  for (g in 1:3) {
    next_pop = makenextgen(pops[[g]], SP = SP)
    next_pop = makepheno(next_pop, mu = mu, sex_diff = sex_diff)
    pops[[g + 1]] = next_pop
    
    summary_df$Mean_Phenotypic_ADG[g + 1] = mean(next_pop@pheno[, 1])
    summary_df$Gain_From_Previous_Gen[g + 1] = summary_df$Mean_Phenotypic_ADG[g + 1] - summary_df$Mean_Phenotypic_ADG[g]
  }
  # Next 7 generations of EBV selection
  for (g in 4:10) {
    res = run_blup_fnc(
      pop = pops[[g]],
      pop_name = paste0("gen", g),
      prv_data = prv_data,
      prv_ped = prv_ped,
      base_dir = rep_dir,
      exe_dir = dirname(blup_folder_directory) 
    )
    prv_data = res$prv_data
    prv_ped  = res$prv_ped
    
    next_pop = mate_from_ebv(pops[[g]], res, SP = SP)
    next_pop = makepheno(next_pop, mu = mu, sex_diff = sex_diff)
    pops[[g + 1]] = next_pop
    
    summary_df$Mean_Phenotypic_ADG[g + 1] = mean(next_pop@pheno[, 1])
    summary_df$Gain_From_Previous_Gen[g + 1] = summary_df$Mean_Phenotypic_ADG[g + 1] - summary_df$Mean_Phenotypic_ADG[g]
  }
  
  all_reps_list[[rep]] = summary_df
}
#-----------------------------------------------------------------------
# Combine all 20 replicates and summarize
#-----------------------------------------------------------------------
all_reps_df = bind_rows(all_reps_list)

final_summary_df = all_reps_df %>%
  group_by(Generation, Mating_Type) %>%
  summarise(
    Overall_Mean_ADG = mean(Mean_Phenotypic_ADG, na.rm = TRUE),
    SD_ADG = sd(Mean_Phenotypic_ADG, na.rm = TRUE),
    SE_ADG = SD_ADG / sqrt(n_reps),
    Mean_Gain_Prev_Gen = mean(Gain_From_Previous_Gen, na.rm = TRUE),
    .groups = "drop"
  )
#--------------------------------------------------------------
# 7-gen EBV selection total ADG change (Gen 3 -> Gen 10)
#------------------------------------------------------------------
adg_change_7gen = round(
  final_summary_df$Overall_Mean_ADG[final_summary_df$Generation == 10] -
    final_summary_df$Overall_Mean_ADG[final_summary_df$Generation == 3], 3)

cat("Average 7-gen EBV selection ADG change across 20 reps:", adg_change_7gen, "\n")

#-----------------------------------------------------
# Phenotypic ADG progression curve across generations
#-----------------------------------------------------
y_top = max(all_reps_df$Mean_Phenotypic_ADG, na.rm = TRUE)

p = ggplot() +
  geom_line(data = all_reps_df, 
            aes(x = Generation, y = Mean_Phenotypic_ADG, group = Replicate), 
            color = "grey75", alpha = 0.5, linewidth = 0.5) +
  geom_errorbar(data = final_summary_df,
                aes(x = Generation, ymin = Overall_Mean_ADG - SE_ADG, ymax = Overall_Mean_ADG + SE_ADG),
                width = 0.2, color = "#1b6ca8") +
  geom_line(data = final_summary_df, 
            aes(x = Generation, y = Overall_Mean_ADG), 
            linewidth = 1.3, color = "#1b6ca8") +
  geom_point(data = final_summary_df, 
             aes(x = Generation, y = Overall_Mean_ADG), 
             size = 3, color = "#1b6ca8") +
  geom_vline(xintercept = 3, linetype = "dashed", color = "grey40") +
  annotate("text", x = 1.5, y = y_top, label = "Random (1-3)", size = 3.5) +
  annotate("text", x = 6.5, y = y_top, label = "EBV Selection (4-10)", size = 3.5) +
  scale_x_continuous(breaks = 0:10) +
  labs(
    title = paste0("Phenotypic ADG Curve Across Generations (", n_reps, " Replications)"),
    subtitle = paste0("Mean ± SE (Blue) & Individual Replicates (Grey) | Avg 7-gen Gain: ", adg_change_7gen),
    x = "Generation",
    y = "Mean Phenotypic ADG"
  ) +
  theme_minimal()

print(p)
#-----------------------------------------------------------------------------
# Write the results and save plot
#-----------------------------------------------------------------------------
write.csv(all_reps_df, file = file.path(blup_folder_directory, "all_20_replicates_raw.csv"), row.names = FALSE)
write.csv(final_summary_df, file = file.path(blup_folder_directory, "phenotypic_improvement_20reps_summary.csv"), row.names = FALSE)
ggsave(filename = file.path(blup_folder_directory, "ADG_curve_20reps.png"), plot = p, width = 8, height = 5, dpi = 300)


#---------------------------------------------------------------------------------------
#estimating the variance components and compare it with true variance components
#--------------------------------------------------------------------------------------------


estimate_gen10_vce = function(target_dir) {
  
  bluppar_lines = c(
    "# BLUPF90 parameter file created by RENUMF90",
    "DATAFILE",
    " renf90.dat",
    "NUMBER_OF_TRAITS",
    "           1",
    "NUMBER_OF_EFFECTS",
    "           3",
    "OBSERVATION(S)",
    "    1",
    "WEIGHT(S)",
    " ",
    "EFFECTS: POSITIONS_IN_DATAFILE NUMBER_OF_LEVELS TYPE_OF_EFFECT[EFFECT NESTED]",
    " 2         2 cross ",
    " 3      5820 cross ",
    " 4      1400 cross ",
    "RANDOM_RESIDUAL VALUES",
    "  0.60000    ",
    " RANDOM_GROUP",
    "     2",
    " RANDOM_TYPE",
    " add_an_upginb",
    " FILE",
    "renadd02.ped                                                                    ",
    "(CO)VARIANCES",
    "  0.30000    ",
    " RANDOM_GROUP",
    "     3",
    " RANDOM_TYPE",
    " diagonal     ",
    " FILE",
    "                                                                                ",
    "(CO)VARIANCES",
    "  0.10000    ",
    "OPTION method VCE",
    "OPTION sol se"
  )
  
  writeLines(bluppar_lines, con = file.path(target_dir, "bluppar.txt"))
  
  old_dir = getwd()
  setwd(target_dir)
  on.exit(setwd(old_dir), add = TRUE)
  
#----------------------------------
  #remove old log file if exited
#--------------------------------------
  if (file.exists("blupf90.log")) file.remove("blupf90.log")
  
  system("blupf90+.exe", input = "bluppar.txt", show.output.on.console = FALSE)
  
 
  if (!file.exists("blupf90.log")) {
    stop(paste("Error: blupf90.log was not created in", target_dir))
  }
  
  res_lines = readLines("blupf90.log")
  
  
  

  va_idx = grep("Genetic variance\\(s\\) for effect\\s+2", res_lines)
  va_est = as.numeric(trimws(res_lines[tail(va_idx, 1) + 1]))
  
 
  
  vc_idx = grep("Genetic variance\\(s\\) for effect\\s+3", res_lines)
  vc_est = as.numeric(trimws(res_lines[tail(vc_idx, 1) + 1]))
  
 
  
  ve_idx = grep("Residual variance\\(s\\)", res_lines)
  ve_est = as.numeric(trimws(res_lines[tail(ve_idx, 1) + 1]))
  
  return(data.frame(
    Va = va_est,
    Vc = vc_est,
    Ve = ve_est
  ))
}

#---------------------------------------------------------------
#loop for estimating VCE
#-----------------------------------------------
blup_folder_directory = "B:/my project/blup_selection_output"
n_reps = 20

vce_results_list = vector("list", n_reps)

for (rep in 1:n_reps) {
  cat("....Running VCE at Gen 10 for Replication:", rep, "of", n_reps, "....\n")
  
  gen10_folder = file.path(blup_folder_directory, paste0("rep_", rep), "gen10")
  
  vce_df_rep = estimate_gen10_vce(target_dir = gen10_folder)
  
  vce_df_rep$Replicate = as.character(rep)
  vce_df_rep$Vp = vce_df_rep$Va + vce_df_rep$Vc + vce_df_rep$Ve
  vce_df_rep$h2 = vce_df_rep$Va / vce_df_rep$Vp
  vce_df_rep$c2 = vce_df_rep$Vc / vce_df_rep$Vp
  vce_df_rep$e2 = vce_df_rep$Ve / vce_df_rep$Vp
  
  vce_results_list[[rep]] = vce_df_rep
}


vce_all_reps_df = bind_rows(vce_results_list) %>%
  select(Replicate, Va, Vc, Ve, Vp, h2, c2, e2)

mean_summary_row = data.frame(
  Replicate = "Mean (20 Reps)",
  Va = mean(vce_all_reps_df$Va, na.rm = TRUE),
  Vc = mean(vce_all_reps_df$Vc, na.rm = TRUE),
  Ve = mean(vce_all_reps_df$Ve, na.rm = TRUE),
  Vp = mean(vce_all_reps_df$Vp, na.rm = TRUE),
  h2 = mean(vce_all_reps_df$h2, na.rm = TRUE),
  c2 = mean(vce_all_reps_df$c2, na.rm = TRUE),
  e2 = mean(vce_all_reps_df$e2, na.rm = TRUE)
)

final_vce_df = bind_rows(vce_all_reps_df, mean_summary_row)
#-------------------------
#print csv 
#------------------------
print(final_vce_df)
write.csv(final_vce_df, file = file.path(blup_folder_directory, "gen10_VCE_20reps_with_mean.csv"), row.names = FALSE)
#--------------------
#PLOTING
#----------
plot_df = vce_all_reps_df %>%
  select(Replicate, h2, c2, e2) %>%
  pivot_longer(cols = c(h2, c2, e2), names_to = "Component", values_to = "Estimated_Value") %>%
  group_by(Component) %>%
  summarise(
    Gen10_Mean = mean(Estimated_Value, na.rm = TRUE),
    SD = sd(Estimated_Value, na.rm = TRUE),
    SE = SD / sqrt(n_reps),
    .groups = "drop"
  ) %>%
  mutate(
    Initial_Value = case_when(
      Component == "h2" ~ 0.30,
      Component == "c2" ~ 0.10,
      Component == "e2" ~ 0.60
    ),
    Component_Label = factor(Component,
                             levels = c("h2", "c2", "e2"),
                             labels = c("Heritability (h²)", "Common Env (c²)", "Residual (e²)"))
  )

plot_long = plot_df %>%
  select(Component_Label, Initial_Value, Gen10_Mean, SE) %>%
  pivot_longer(cols = c(Initial_Value, Gen10_Mean), names_to = "Stage", values_to = "Value") %>%
  mutate(
    Stage = factor(Stage,
                   levels = c("Initial_Value", "Gen10_Mean"),
                   labels = c("Initial (Gen 0)", "Gen 10 (VCE Mean ± SE)")),
    SE_plot = ifelse(Stage == "Gen 10 (VCE Mean ± SE)", SE, NA_real_)
  )

p_vce = ggplot(plot_long, aes(x = Component_Label, y = Value, fill = Stage)) +
  geom_bar(stat = "identity", position = position_dodge(width = 0.78), width = 0.68) +
  geom_errorbar(aes(ymin = Value - SE_plot, ymax = Value + SE_plot),
                position = position_dodge(width = 0.78), width = 0.2, na.rm = TRUE) +

  geom_text(aes(label = sprintf("%.5f", Value), 
                y = ifelse(is.na(SE_plot), Value + 0.02, Value + SE_plot + 0.02)),
            position = position_dodge(width = 0.78), size = 3.2, fontface = "bold") +
  scale_fill_manual(values = c("Initial (Gen 0)" = "#7f8c8d", "Gen 10 (VCE Mean ± SE)" = "#1b6ca8")) +
  ylim(0, max(plot_long$Value + ifelse(is.na(plot_long$SE_plot), 0, plot_long$SE_plot), na.rm = TRUE) + 0.08) +
  labs(
    title = "EFFECT OF SELECTION(EBV) ON VARIANCE COMPONENT",
    subtitle = "Comparison of True varinace components with AI-REML (VCE) estimates after 7 generations of EBV selection(20 replication)",
    x = "Variance Component Ratio",
    y = "Proportion of Phenotypic Variance",
    fill = "Stage"
  ) +
  theme_minimal(base_size = 12) +
  theme(legend.position = "top")

print(p_vce)
#--------------
#saving the plot as pdf
#--------------
ggsave(
  filename = file.path(blup_folder_directory, "Gen10_VCE_comparison_plot_5dec.pdf"),
  plot = p_vce,
  width = 10,
  height = 6 )
