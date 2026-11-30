#!/usr/bin/env Rscript
# 620 | Caracterizacion ambiental de 19 sitios. Una ejecucion produce todos los resultados.
# No requiere conda ni Python. No altera el libro original.
options(stringsAsFactors = FALSE, warn = 1)
Sys.setenv(TZ = "UTC")
argv <- commandArgs(trailingOnly = TRUE)
arg <- function(key, default = NULL) {
  k <- match(key, argv)
  if (is.na(k)) return(default)
  if (k == length(argv)) stop("Falta valor para ", key)
  argv[k + 1L]
}
src <- sub("^--file=", "", commandArgs()[grepl("^--file=", commandArgs())][1])
root <- normalizePath(file.path(dirname(src), ".."), mustWork = TRUE)
input <- arg("--input", file.path(root, "datos", "Bacterias_Fisicos_y_nutrientes.xlsx"))
outroot <- arg("--out-root", file.path(root, "resultados_finales"))
seed <- as.integer(arg("--seed", "20260924")); set.seed(seed)
runid <- paste0("620_fisicoquimica_", format(Sys.time(), "%Y%m%d_%H%M%S"), "_", Sys.getpid())
run <- file.path(outroot, runid)
for (x in c("", "tablas", "figuras", "logs", "rds", "codigo", "auditoria"))
  dir.create(file.path(run, x), recursive = TRUE, showWarnings = FALSE)
status <- function(s, detail = "") writeLines(c(paste("status:", s), paste("detail:", detail),
  paste("UTC:", format(Sys.time(), tz = "UTC", usetz = TRUE)), paste("run_dir:", normalizePath(run))), file.path(run, "620_STATUS.txt"))
status("RUNNING")
logfile <- file.path(run, "logs", "620_log.txt")
log <- function(...) { z <- paste(format(Sys.time(), tz = "UTC"), "UTC |", paste(..., collapse = " ")); cat(z, "\n"); cat(z, "\n", file = logfile, append = TRUE) }
pack <- function() {
  old <- getwd(); on.exit(setwd(old)); setwd(outroot)
  utils::tar(paste0(runid, ".tar.gz"), files = runid, compression = "gzip", tar = "internal")
}
main <- function() {
  required <- c("readxl", "data.table", "lme4", "pbkrtest", "emmeans", "ggplot2", "patchwork", "jsonlite", "digest", "clubSandwich")
  absent <- required[!vapply(required, requireNamespace, logical(1), quietly = TRUE)]
  if (length(absent)) stop("Instale primero: ", paste(absent, collapse = ", "), ". Use 620_instalar_dependencias.R")
  suppressPackageStartupMessages({library(data.table); library(ggplot2)})
  data.table::setDTthreads(1)
  stopifnot(file.exists(input))
  wr <- function(x, name) fwrite(x, file.path(run, "tablas", paste0(name, ".csv")), na = "NA")
  stages <- c("Degraded", "Early restoration", "Intermediate restoration", "Advanced restoration", "Conserved")
  locs <- c("Carmen", "Cozumel", "Tuxpan")
  mapping <- fread(file.path(root, "config", "sitios_estadios.csv"))
  aesthetic <- fread(file.path(root, "config", "estetica.csv"))
  colors <- setNames(aesthetic[type == "stage", value], aesthetic[type == "stage", level])
  shapes <- setNames(as.numeric(aesthetic[type == "locality_shape", value]), aesthetic[type == "locality_shape", level])
  site_order <- mapping$site_id
  read_sheet <- function(sheet) {
    z <- as.data.table(readxl::read_excel(input, sheet = sheet, .name_repair = "minimal"))
    setnames(z, paste0("c", seq_len(ncol(z)))); z[, source_row := .I + 1L]; z
  }
  phys <- read_sheet("Fisicoquimicos"); nut <- read_sheet("Nutrientes")
  stopifnot(nrow(phys) == 228L, nrow(nut) == 171L, ncol(phys) == 18L, ncol(nut) == 41L)
  clean_meta <- function(z) z[, .(locality = trimws(c1), local_site = trimws(c9), profile = trimws(c10),
     depth_label = trimws(as.character(c11)), date = as.character(c2), original_condition = c3,
     original_name = c4, project_id = c5, restoration_year = c6, latitude = c7, longitude = c8, source_row)]
  p <- cbind(clean_meta(phys), phys[, .(temperature = c12, salinity = c13, pH = c14,
    redox_field = c15, redox = c16, inundation_cm = c17)])
  n <- cbind(clean_meta(nut)[, .(locality, local_site, profile, depth_label, nutrient_row = source_row)],
    nut[, .(nitrite_N = c12 * c14, nitrate_N = c18, ammoniacal_N = c25,
             phosphate = c33, sulfide = c39)])
  key <- c("locality", "local_site", "profile", "depth_label")
  stopifnot(!anyDuplicated(p[, ..key]), !anyDuplicated(n[, ..key]))
  residual_formula <- data.table(check = c("redox_O_plus235", "nitrite_dilution", "NH_N_24_div_volume", "NH3_derived", "NH4_derived", "PO4_dilution", "sulfide_dilution"),
    max_abs_error = c(max(abs(phys$c16 - phys$c15 - 235), na.rm = TRUE),
      max(abs(nut$c15 - nut$c12 * nut$c14 * 3.2857)), max(abs(nut$c25 - nut$c22 * 24 / nut$c23)),
      max(abs(nut$c26 - nut$c25 * 1.2143)), max(abs(nut$c27 - nut$c26 * .944)),
      max(abs(nut$c33 - nut$c30 * nut$c32)), max(abs(nut$c39 - nut$c36 * nut$c38))))
  stopifnot(all(residual_formula$max_abs_error < 1e-8))
  wr(residual_formula, "00_auditoria_formulas")
  surface <- merge(p[depth_label == "Sup"], mapping, by = c("locality", "local_site"), all.x = TRUE, sort = FALSE)
  d <- merge(p[depth_label != "Sup"], n, by = key, all = TRUE, sort = FALSE)
  d <- merge(d, mapping, by = c("locality", "local_site"), all.x = TRUE, sort = FALSE)
  d[, depth_cm := as.integer(depth_label)]
  d[, `:=`(depth = factor(depth_cm, levels = c(5,20,40)), locality = factor(locality, levels = locs),
    stage = factor(stage, levels = stages), site_id = factor(site_id, levels = site_order))]
  d[, `:=`(profile_id = factor(paste(site_id, profile, sep = "_")), site_depth = factor(paste(site_id, depth_cm, sep = "_")))]
  setorder(d, site_id, profile, depth_cm)
  vars <- c("temperature", "salinity", "pH", "redox", "nitrite_N", "nitrate_N", "ammoniacal_N", "phosphate", "sulfide")
  labels <- c("Temperatura (°C)", "Salinidad (ups)", "pH", "Redox registrado (mV)", "Nitrito como N (mg/L)", "Nitrato como N (mg/L)", "N amoniacal (mg/L)", "Fosfato (mg/L)", "Sulfuro (mg/L)")
  units <- c("degC", "ups", "pH", "mV", "mg N/L", "mg N/L", "mg N/L", "mg PO4/L", "mg S/L")
  label <- setNames(labels, vars)
  stopifnot(nrow(d) == 171L, uniqueN(d$site_id) == 19L, uniqueN(d$profile_id) == 57L,
    uniqueN(d$site_depth) == 57L, !anyNA(d[, c("site_id", "stage", "locality", "depth", vars), with = FALSE]),
    all(d[, .N, by = .(site_id, depth)]$N == 3L), all(d[, .N, by = profile_id]$N == 3L),
    nrow(d[matched_51 == 1L]) == 153L, nrow(surface) == 57L)
  stopifnot(all(d[stage == "Conserved", grepl("Preservado", original_condition)]),
            all(d[stage == "Degraded", grepl("Degradado", original_condition)]))
  log("Auditado:", nrow(d), "observaciones sedimentarias; 19 sitios; 57 perfiles; 9 variables no duplicadas.")
  wr(d, "01_sedimento_171_originales"); wr(surface, "02_superficie_57_separada")
  wr(unique(d[, .(site_id, locality, local_site, stage, original_condition, original_name, project_id, date, restoration_year, matched_51)]), "03_sitios_diseno")
  wr(unique(d[, .(site_id, locality, stage)])[, .(n_sites = .N), by = .(locality, stage)], "04_replicacion_sitios")
  long <- melt(d, id.vars = c("site_id", "locality", "stage", "profile", "profile_id", "depth", "depth_cm", "matched_51"), measure.vars = vars, variable.name = "variable")
  sm <- long[, .(n = .N, mean = mean(value), median = median(value), sd = sd(value), min = min(value), max = max(value)),
    by = .(site_id, locality, stage, depth, depth_cm, matched_51, variable)]
  wr(sm, "05_resumen_sitio_profundidad_513")
  means <- d[, lapply(.SD, mean), by = .(site_id, locality, stage, depth, depth_cm, matched_51), .SDcols = vars]
  setorder(means, site_id, depth_cm)
  means[, sample_id := ifelse(matched_51 == 1L, paste0(site_id, "_", ifelse(locality == "Carmen", match(depth_cm, c(5,20,40)), match(depth_cm, c(40,20,5)))), NA_character_)]
  wr(means, "06_medias_ambientales_57")
  bridge <- merge(means[matched_51 == 1L], dcast(sm, site_id + depth_cm ~ variable, value.var = c("sd", "min", "max")), by = c("site_id", "depth_cm"))
  stopifnot(nrow(bridge) == 51L, !anyNA(bridge$sample_id), !anyDuplicated(bridge$sample_id))
  wr(bridge, "07_puente_metagenomas_51_medias_y_dispersion")
  delta <- dcast(long, site_id + locality + stage + profile_id + variable ~ depth_cm, value.var = "value")
  delta[, `:=`(delta20_5 = `20` - `5`, delta40_5 = `40` - `5`)]
  wr(delta, "08_diferencias_pareadas_513")
  wr(delta[, .(n_profiles = .N, median_delta40_5 = median(delta40_5), mean_delta40_5 = mean(delta40_5), n_increase = sum(delta40_5 > 0), n_decrease = sum(delta40_5 < 0), n_tie = sum(delta40_5 == 0)), by = .(locality, variable)], "09_cambios_verticales_localidad")
  tr <- data.table(variable = vars, label = labels, unit_reported = units, transform = c(rep("identity",4), rep("asinh(x / scale)",5)),
    scale = vapply(vars, function(v) if (v %in% vars[1:4]) 1 else median(d[[v]][d[[v]] > 0]), numeric(1)),
    source = c(paste0("Fisicoquimicos!", c("L", "M", "N", "P")), "Nutrientes!L*N", "Nutrientes!R", "Nutrientes!Y", "Nutrientes!AG", "Nutrientes!AM"))
  wr(tr, "10_diccionario_transformaciones")
  transform_v <- function(x,v) if (v %in% vars[1:4]) x else asinh(x / tr[variable == v, scale])
  # Transformar las medias en la PCA; transformar observaciones individuales en los modelos.
  pm <- sapply(vars, function(v) transform_v(means[[v]], v))
  pca <- prcomp(pm, center = TRUE, scale. = TRUE)
  # Orientacion reproducible y descriptiva: carga positiva mayor en cada componente.
  for (j in seq_len(ncol(pca$rotation))) if (pca$rotation[which.max(abs(pca$rotation[,j])),j] < 0) {
    pca$rotation[,j] <- -pca$rotation[,j]; pca$x[,j] <- -pca$x[,j]
  }
  pvar <- pca$sdev^2 / sum(pca$sdev^2)
  scores <- cbind(means[, .(site_id, locality, stage, depth_cm, matched_51, sample_id)], as.data.table(pca$x))
  wr(scores, "11_PCA_scores_57"); wr(data.table(variable = vars, pca$rotation), "12_PCA_cargas")
  wr(data.table(axis = paste0("PC", 1:9), fraction = pvar, cumulative = cumsum(pvar)), "13_PCA_varianza")
  saveRDS(pca, file.path(run, "rds", "620_PCA.rds"))
  log("PCA: PC1", round(pvar[1]*100,1), "%; PC2", round(pvar[2]*100,1), "%.")
  control <- lme4::lmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 200000))
  re <- "(1 | site_id) + (1 | profile_id) + (1 | site_depth)"
  # site_depth reconoce respuestas verticales propias de cada sitio, compartidas por A/B/C.
  formula_full <- as.formula(paste("y ~ locality * depth + stage * depth +", re))
  formula_base <- as.formula(paste("y ~ locality * depth +", re))
  formula_add <- as.formula(paste("y ~ locality * depth + stage +", re))
  tests <- list(); diagnostics <- list(); variances <- list(); effects <- list(); fits <- list(); residuals_all <- list(); influence <- list()
  for (v in vars) {
    log("Modelo", v)
    dd <- copy(d); dd[, y := transform_v(get(v), v)]
    dd[, y := as.numeric(scale(y))] # estabilidad numerica; pruebas invariantes a esta escala
    fit <- lme4::lmer(formula_full, data = dd, REML = TRUE, control = control)
    base <- lme4::lmer(formula_base, data = dd, REML = TRUE, control = control)
    add <- lme4::lmer(formula_add, data = dd, REML = TRUE, control = control)
    stopifnot(is.null(attr(lme4::getME(fit, "X"), "col.dropped")))
    fits[[v]] <- fit
    for (testname in c("stage_global", "stage_by_depth")) {
      kr <- pbkrtest::KRmodcomp(fit, if (testname == "stage_global") base else add)$stats
      tests[[paste(v, testname)]] <- data.table(variable = v, test = testname, F = kr$Fstat, df_num = kr$ndf, df_den = kr$ddf, p = kr$p.value)
    }
    rz <- residuals(fit) / sigma(fit)
    sd_groups <- tapply(rz, interaction(dd$locality, dd$depth), sd)
    skew <- mean((rz-mean(rz))^3)/mean((rz-mean(rz))^2)^1.5
    excess <- mean((rz-mean(rz))^4)/mean((rz-mean(rz))^2)^2 - 3
    conv_messages <- fit@optinfo$conv$lme4$messages
    bad_conv <- conv_messages[!grepl("boundary.*singular", conv_messages)]
    diag <- data.table(variable = v, singular = lme4::isSingular(fit), converged = fit@optinfo$conv$opt == 0 && length(bad_conv) == 0L,
      max_abs_std_residual = max(abs(rz)), residual_skew = skew, residual_excess_kurtosis = excess,
      residual_sd_max_min = max(sd_groups)/min(sd_groups), n_sites = 19L, n_profiles = 57L, n_observations = 171L)
    diagnostics[[v]] <- diag
    for (kind in c("base", "full")) {
      vc <- as.data.table(as.data.frame(lme4::VarCorr(if (kind == "base") base else fit)))
      vc[, `:=`(variable = v, model = kind, variance_fraction = vcov/sum(vcov))]; variances[[paste(v,kind)]] <- vc
    }
    em <- emmeans::emmeans(fit, ~ stage | depth, weights = "equal", lmer.df = "kenward-roger")
    # summary_emm preserves its subclass under as.data.frame; convert columns
    # explicitly to avoid recursive dispatch in some data.table releases.
    ct <- as.data.table(as.list(summary(emmeans::contrast(em, "trt.vs.ctrl", ref = 5), infer = c(TRUE, FALSE), adjust = "none")))
    ct[, `:=`(variable = v, scale = "SD of transformed individual response", interval = "pointwise 95%; not multiplicity-adjusted")]
    raw_sd <- sd(d[[v]])
    ct[, `:=`(estimate_original_unit = if (v %in% vars[1:4]) estimate*raw_sd else NA_real_,
      lower_original_unit = if (v %in% vars[1:4]) lower.CL*raw_sd else NA_real_,
      upper_original_unit = if (v %in% vars[1:4]) upper.CL*raw_sd else NA_real_)]
    effects[[v]] <- ct
    residuals_all[[v]] <- data.table(variable=v, fitted = fitted(fit), residual = rz, site_id=dd$site_id, locality=dd$locality, depth=dd$depth)
    # Influencia: solo magnitud de cambio de coeficientes, sin buscar nuevos p-valores.
    se <- sqrt(diag(as.matrix(vcov(fit)))); bf <- lme4::fixef(fit)
    for (s in site_order) {
      ff <- suppressWarnings(lme4::lmer(formula_full, data = dd[site_id != s], REML = TRUE, control = control))
      bc <- lme4::fixef(ff); shared <- intersect(names(bf), names(bc))
      influence[[paste(v,s)]] <- data.table(variable=v, omitted_site=s,
        max_abs_coefficient_change_SE=max(abs((bc[shared]-bf[shared])/se[shared])), singular=lme4::isSingular(ff))
    }
  }
  tt <- rbindlist(tests); tt[, q_BH_18 := p.adjust(p, "BH", n = 18L)]
  dg <- rbindlist(diagnostics)
  dg[, residual_flag := abs(residual_skew) > 1 | residual_excess_kurtosis > 2 | residual_sd_max_min > 3]
  tt <- merge(tt, dg[, .(variable, singular, converged, residual_flag)], by="variable", sort=FALSE)
  wr(tt, "14_pruebas_KR_FDR18"); wr(dg, "15_diagnosticos_modelos"); wr(rbindlist(variances), "16_componentes_varianza")
  wr(rbindlist(effects), "17_contrastes_estadio_conservado_IC95")
  wr(rbindlist(influence), "18_influencia_exclusion_sitio")
  saveRDS(fits, file.path(run,"rds","620_modelos_completos.rds"))
  # Control dirigido de inferencia si los residuos o la covarianza no sostienen el modelo primario.
  # CR2 agrupa por los 19 sitios completos, no por perfil o profundidad.
  robust <- list()
  if (requireNamespace("clubSandwich", quietly=TRUE)) for (v in dg[residual_flag == TRUE | singular == TRUE, variable]) {
    dd <- copy(d); dd[, y := as.numeric(scale(transform_v(get(v), v)))]
    lmfit <- lm(y ~ locality * depth + stage * depth, data=dd)
    bnames <- names(coef(lmfit))
    for (testname in c("stage_global", "stage_by_depth")) {
      ii <- which(grepl("stage", bnames) & (testname == "stage_global" | grepl(":", bnames)))
      ans <- tryCatch(clubSandwich::Wald_test(lmfit, constraints=clubSandwich::constrain_zero(ii),
        vcov="CR2", cluster=dd$site_id, test="HTZ"), error=function(e) NULL)
      if (!is.null(ans)) robust[[paste(v,testname)]] <- data.table(variable=v, test=testname,
        F=ans$Fstat, df_num=ans$df_num, df_den=ans$df_denom, p=ans$p_val)
    }
  }
  if (length(robust)) {
    rr <- rbindlist(robust)
    rr[, valid_test := is.finite(p) & is.finite(df_den) & df_den > 0]
    rr[, status := ifelse(valid_test, "estimable", "not_estimable_insufficient_effective_df")]
    rr[valid_test == FALSE, `:=`(F = NA_real_, p = NA_real_)]
    rr[, q_BH_18_conservative := p.adjust(p,"BH",n=18L)]
    wr(rr,"19_CR2_control_diagnostico")
  } else wr(data.table(note="No targeted CR2 check run"),"19_CR2_control_diagnostico")
  # Tres relaciones exploratorias; separacion entre sitios, entre perfiles y dentro de perfil.
  assoc <- list()
  pairs <- list(c("salinity","redox"), c("redox","sulfide"), c("redox","ammoniacal_N"))
  for (pair in pairs) {
    x <- pair[1]; y <- pair[2]; dd <- copy(d)
    dd[, xx := as.numeric(scale(get(x)))]; dd[, y := as.numeric(scale(transform_v(get(y),y)))]
    dd[, xb := mean(xx), by=site_id]; dd[, xp0 := mean(xx), by=profile_id]
    dd[, `:=`(xp = xp0 - xb, xw = xx - xp0)]
    af <- lme4::lmer(as.formula(paste("y ~ locality * depth + stage + xb + xp + xw +", re)),data=dd,REML=TRUE,control=control)
    V <- pbkrtest::vcovAdj(af); b <- lme4::fixef(af)
    for (nm in c("xb","xp","xw")) {
      L <- matrix(0,1,length(b)); L[1,match(nm,names(b))] <- 1
      kr <- pbkrtest::KRmodcomp(af,L)$stats; se <- sqrt(V[nm,nm]); tcrit <- qt(.975,kr$ddf)
      assoc[[paste(x,y,nm)]] <- data.table(predictor=x,response=y,component=nm,estimate=b[nm],SE=se,
        lower=b[nm]-tcrit*se,upper=b[nm]+tcrit*se,df=kr$ddf,p=kr$p.value,singular=lme4::isSingular(af))
    }
  }
  aa <- rbindlist(assoc); aa[,q_BH_9:=p.adjust(p,"BH",n=9L)]; wr(aa,"20_asociaciones_exploratorias_escalas")
  # Diferencias de medias contra cada referencia local; descripcion, sin p-valores.
  ref <- sm[stage == "Conserved", .(locality,depth_cm,variable,ref_site=site_id,ref_mean=mean,ref_min=min,ref_max=max)]
  rd <- merge(sm, ref, by=c("locality","depth_cm","variable"), allow.cartesian=TRUE)
  rd <- rd[as.character(site_id) != as.character(ref_site)]
  rd[,`:=`(difference = mean-ref_mean, reference_matched_51 = ref_site %in% c("CC5","CZ3","TX1"))]
  wr(rd,"21_diferencias_referencias_locales")
  # Variacion entre perfiles a la misma profundidad como fraccion del rango entre medias de sitios locales.
  heter <- copy(sm); heter[, within_site_range := max-min]
  heter[, local_range_site_means := max(mean)-min(mean), by=.(locality,depth_cm,variable)]
  heter[, fraction_range := within_site_range/local_range_site_means]
  wr(heter,"22_heterogeneidad_local")
  source(file.path(root,"scripts_finales","620_figuras.R"), local=TRUE)
  saveRDS(list(sediment=d,surface=surface,means=means,summary=sm,bridge=bridge,transforms=tr,design=mapping), file.path(run,"rds","620_datos_limpios.rds"))
  audit <- list(analysis="620", seed=seed, input_sha256=digest::digest(file=input,algo="sha256"), n_sites=19,n_profiles=57,n_sediment=171,n_surface=57,n_PCA=57,n_bridge=51,
    model_full=deparse(formula_full), family_primary_tests=18, fixed_stage_levels=stages,
    transform_note="Nutrients: asinh(x / median_positive_of_171), no LOD replacement; physical: identity",
    unresolved_protocol=c("nutrient method units and dilution volumes", "phosphate zero and repeated 0.003: LOD unknown", "redox electrode and +235 mV reference", "physical pooling correspondence for metagenomes"),
    scope="Observational environmental characterization; no new metagenomic analysis", packages=setNames(lapply(required,function(k)as.character(packageVersion(k))),required))
  jsonlite::write_json(audit,file.path(run,"auditoria","620_manifest.json"),pretty=TRUE,auto_unbox=TRUE)
  writeLines(capture.output(sessionInfo()),file.path(run,"logs","620_sessionInfo.txt"))
  file.copy(list.files(file.path(root,"scripts_finales"), full.names=TRUE), file.path(run,"codigo"), overwrite=TRUE)
  for (f in list.files(file.path(root,"config"),full.names=TRUE)) file.copy(f,file.path(run,"codigo"),overwrite=TRUE)
  log("Completado. Pruebas primarias con q < 0.05:", sum(tt$q_BH_18 < .05))
  status("PASS", "Analisis ejecutado. Nutrientes interpretados en la escala registrada; consulte auditoria y diagnosticos.")
}
code <- tryCatch({main(); 0L}, error=function(e) {status("FAILED",conditionMessage(e)); log("ERROR:",conditionMessage(e)); 1L})
tryCatch(pack(),error=function(e)log("No se pudo empaquetar:",conditionMessage(e)))
cat("ESTADO:", if(code==0L)"PASS" else "FAILED", "\nCARPETA:", normalizePath(run), "\nPAQUETE:", file.path(outroot,paste0(runid,".tar.gz")),"\n")
quit(save="no",status=code)
