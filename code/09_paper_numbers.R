# Writes every number quoted in the paper to numbers.tex as a LaTeX macro, from the
# output files. Run last: Rscript code/09_paper_numbers.R

suppressPackageStartupMessages(library(data.table))

f2 <- function(x) formatC(x, format = "f", digits = 2)
f3 <- function(x) formatC(x, format = "f", digits = 3)
f1 <- function(x) formatC(x, format = "f", digits = 1)
f0 <- function(x) formatC(round(x), format = "d", big.mark = ",")
sgn2 <- function(x) { s <- f2(x); if (s == "-0.00") "0.00" else sub("^-", "$-$", s) }
sci <- function(p) {           # P value as a x 10^-b
  e <- floor(log10(p)); m <- p / 10^e
  sprintf("%s \\times 10^{%d}", formatC(m, format = "f", digits = 1), e)
}

M <- list()
add <- function(name, value) M[[name]] <<- value

# ---- polymer model: main sweep --------------------------------------------------
r <- fread("output/run_summary.csv")
add("toyNrep", r[regime == "introduction", .N, by = beta][1, N])
add("toyAnullLo", f1(min(r[regime == "null", A])))
add("toyAnullHi", f1(max(r[regime == "null", A])))
add("toyAintroHi", f1(max(r[regime == "introduction", A])))
add("toyAselHi", f1(max(r[regime == "selection", A])))
add("toyERnullLo", f2(min(r[regime == "null", explor_ratio])))
add("toyERnullHi", f2(max(r[regime == "null", explor_ratio])))
add("toyERintroLo", f2(min(r[regime == "introduction", explor_ratio])))
add("toyERselLo", f2(min(r[regime == "selection", explor_ratio])))

pair <- fread("output/matched_pair.csv")
add("toyPairAintro", f1(pair[regime == "introduction", A]))
add("toyPairAsel", f1(pair[regime == "selection", A]))
add("toyPairERintro", f2(pair[regime == "introduction", explor_ratio]))
add("toyPairERsel", f2(pair[regime == "selection", explor_ratio]))

b <- r[A0 >= 20 & A0 <= 60]
bi <- b[regime == "introduction", delta_mean_a]; bs <- b[regime == "selection", delta_mean_a]
add("toyBandDintro", sgn2(mean(bi))); add("toyBandSDintro", f2(sd(bi))); add("toyBandNintro", length(bi))
add("toyBandDsel", sgn2(mean(bs)));   add("toyBandSDsel", f2(sd(bs)));   add("toyBandNsel", length(bs))
add("toyBandP", sci(wilcox.test(bi, bs)$p.value))

sim <- readRDS("output/simulations.rds")
sl <- merge(sim$slopes, r[, .(run_id, regime, A0)], by = "run_id")
sl <- sl[regime == "null" | (A0 >= 20 & A0 <= 60)]
add("toyRateNull", f3(median(sl[regime == "null", rate])))
add("toyRateIntro", f3(median(sl[regime == "introduction", rate])))
add("toyRateSel", f3(median(sl[regime == "selection", rate])))
add("toyRateUniform", f3(-log(1 - 0.05)))

# ---- polymer model: robustness ------------------------------------------------------
rob <- fread("output/robustness_runs.csv")
slow <- rob[set == "turnover"]
add("robNullSlowA", f1(mean(slow[regime == "null" & d0 == min(d0), A])))
add("robIntroSlowLo", f1(min(slow[regime == "introduction", A])))
add("robIntroSlowHi", f1(max(slow[regime == "introduction", A])))
add("robIntroSlowDlo", sgn2(min(slow[regime == "introduction", d_mean_a_40])))
add("robIntroSlowDhi", sgn2(max(slow[regime == "introduction", d_mean_a_40])))
rp <- rob[set == "replication"]
add("robRepAlo", f1(min(rp$A))); add("robRepAhi", f1(max(rp$A)))
add("robRepN", nrow(rp)); add("robRepNpos", sum(rp$d_mean_a_40 > 0))
add("robRepBetaMin", formatC(min(rp$beta), format = "fg"))
stopifnot(all(rp[d_mean_a_40 <= 0, beta] == min(rp$beta)))
rp3 <- rp[beta > min(beta)]
add("robRepStrongDlo", sgn2(min(rp3$d_mean_a_40))); add("robRepStrongDhi", sgn2(max(rp3$d_mean_a_40)))
add("robSelAhi", f1(max(r[regime == "selection", A])))

# ---- Jirasek et al. Table 1 targets -------------------------------------------------
tg <- fread("data/jirasek2026/table1_targets.csv")
und <- tg[type == "CDI_aq" & role == "undirected"]
add("tgtCDIaq", sprintf("%s to %s", f2(min(und$er_last_mean, und$er_first_mean)),
                        f2(max(und$er_last_mean, und$er_first_mean))))
add("tgtProtLo", f2(min(tg[role == "directed", er_last_mean])))
add("tgtProtHi", f2(max(tg[role == "directed", er_last_mean])))
add("tgtCompLo", f2(min(tg[role == "composition_bias", er_last_mean])))
add("tgtCompHi", f2(max(tg[role == "composition_bias", er_last_mean])))
d_prot <- und$er_last_mean - mean(tg[role == "directed", er_last_mean])
d_comp <- und$er_last_mean - mean(tg[role == "composition_bias", er_last_mean])
add("tgtDiffProt", f2(d_prot)); add("tgtDiffComp", f2(d_comp))
add("gapMeasured", f2(d_comp))

# ---- peptide model -------------------------------------------------------------------
pr <- fread("output/peptides/peptide_sweep.csv")[detection == "top"]
k <- 1000
add("pepUndERkk", f2(mean(pr[regime == "undirected" & N == k, ER])))
add("pepUndNkk", f0(k))
fm <- pr[regime == "formation" & kappa >= 2 & N == k]
add("pepFormDivLo", f0(min(fm$diversity))); add("pepFormDivHi", f0(max(fm$diversity)))
add("pepFormERlo", f2(min(fm$ER))); add("pepFormERhi", f2(max(fm$ER)))
ps <- pr[regime == "persistence" & N == k]
add("pepPersERlo", f2(min(ps$ER))); add("pepPersERhi", f2(max(ps$ER)))
p4 <- pr[regime == "persistence" & kappa == 1 & N == 400]
add("pepPersFourLo", f2(min(p4$ER))); add("pepPersFourHi", f2(max(p4$ER)))
ez <- pr[regime == "enzyme" & N == k]
add("pepEnzERlo", f2(min(ez$ER))); add("pepEnzERhi", f2(max(ez$ER)))
add("pepEnzMissMax", f0(100 * max(ez[, n_missing / (diversity + n_missing)])))
pw <- fread("output/peptides/peptide_sweep.csv")[detection == "weighted" & N == k]
pwm <- pw[, .(ER = mean(ER)), by = .(regime, comp, kappa)]
add("pepWUndER", f2(pwm[regime == "undirected", ER]))
add("pepWLo", f2(min(pwm$ER))); add("pepWHi", f2(max(pwm$ER)))
cp <- pr[regime == "composition" & N == k]
add("pepCompERlo", f2(min(cp$ER))); add("pepCompERhi", f2(max(cp$ER)))
add("pepMissMax", f0(100 * max(pr[, n_missing / (diversity + n_missing)])))
add("pepMissUndMax", f1(100 * max(pr[regime == "undirected", n_missing / (diversity + n_missing)])))

gap <- fread("output/peptides/composition_gap.csv")
eq <- gap[comp == "equal", .(level, rep, N, ER_eq = ER)]
dg <- merge(gap[comp != "equal"], eq, by = c("level", "rep", "N"))[, dER := ER_eq - ER]
strong <- dg[level == max(level)]
add("gapMaxDiff", f2(max(dg$dER)))
add("gapStrongMissMax", f0(100 * max(strong[, n_missing / (diversity + n_missing)])))
default <- dg[level == 3 & N == 1000]
add("gapDefaultLo", f2(min(default$dER))); add("gapDefaultHi", f2(max(default$dER)))

ties <- fread("output/peptides/pathway_ties.csv")
stopifnot(all(ties$a_matches))
sp <- ties[, .(lo = min(ER_draw), hi = max(ER_draw), ago = ER_assemblygo[1],
               div = diversity[1]), by = .(regime, comp, kappa)]
sp[, rng := pmax(hi, ago) - pmin(lo, ago)]
add("tieRangeLo", f2(min(sp$rng))); add("tieRangeHi", f2(max(sp$rng)))
add("tieDrawRangeLo", f2(min(sp$hi - sp$lo))); add("tieDrawRangeHi", f2(max(sp$hi - sp$lo)))
biased <- sp[regime != "undirected"]
stopifnot(all(biased$ago < biased$lo))
u <- sp[regime == "undirected"]
stopifnot(u$lo == u$hi, u$ago == u$lo)
add("tieUndER", f2(u$ago))
fk <- sp[regime == "formation"]
add("tieFormAGO", f2(fk$ago)); add("tieFormLo", f2(fk$lo)); add("tieFormHi", f2(fk$hi))
add("tieFormDiffAGO", f2(u$ago - fk$ago))
add("tieFormDiffLo", f2(u$ago - fk$hi)); add("tieFormDiffHi", f2(u$ago - fk$lo))
add("tieDivLo", f0(min(sp$div))); add("tieDivHi", f0(max(sp$div)))
add("tieNdraws", max(ties$draw))

# ---- natural products vs PubChem (Rutter et al. 2026 data) ------------------------
nn <- fread("output/natprod/natprod_numbers.csv"); setnames(nn, c("k", "v")); NV <- setNames(nn$v, nn$k)
mn <- fread("output/natprod/matching_numbers.csv"); setnames(mn, c("k", "v")); MV <- setNames(mn$v, mn$k)
add("npN", f0(NV["n_coconut"])); add("npPubchemN", f0(NV["n_pubchem"]))
add("npBoundPC", f0(NV["max_bound_pubchem"])); add("npBoundNP", f0(NV["max_bound_coconut"]))
add("npDeficit", f2(NV["mean_deficit"]))
hx <- as.matrix(fread("output/natprod/pubchem_bond_ai_hist_exact.csv", header = FALSE))
add("npPCnonexact", f0(NV["n_pubchem"] - sum(hx)))
add("npNoRepFrac", f0(100 * NV["frac_no_repeat"]))
add("npDefNoRep", f2(NV["deficit_no_repeat"])); add("npDefRep", f2(NV["deficit_repeat"]))
du <- fread("output/natprod/deficit_by_units.csv")
add("npSugarZero", f1(du[feature == "Sugar rings" & count == 0, mean]))
add("npSugarThree", f1(du[feature == "Sugar rings" & count == 3, mean]))
add("npRingZero", f1(du[feature == "Repeated ring systems" & count == 0, mean]))
add("npRingThree", f1(du[feature == "Repeated ring systems" & count == 3, mean]))
add("npSampleN", f0(MV["n_pc_sample"])); add("npSampleDrop", f0(MV["pc_sample_dropped_explicitH"]))
add("npSampleMaxDiff", f2(MV["sample_vs_full_maxdiff"]))
add("npBTpc", f1(MV["nbt_pc"])); add("npBTnp", f1(MV["nbt_np"]))
add("npElPC", f1(MV["nelem_pc"])); add("npElNP", f1(MV["nelem_np"]))
add("npCNOpc", f0(100 * MV["cno_pc"])); add("npCNOnp", f0(100 * MV["cno_np"]))
add("npRaiBT", f2(MV["r_ai_nbt_median"]))
md <- fread("output/natprod/matched_deficits.csv")[min_n == 20]
g <- function(m, s) md[model == m & subset == s]
add("npMatchBond", f2(g("Bonds", "All")$deficit))
add("npMatchBT", f2(g("+ bond types", "All")$deficit))
add("npMatchEl", f2(g("+ elements", "All")$deficit))
add("npMatchBondCNO", f2(g("Bonds", "C, N, O only")$deficit))
add("npMatchBTCNO", f2(g("+ bond types", "C, N, O only")$deficit))
add("npMatchElCNO", f2(g("+ elements", "C, N, O only")$deficit))
add("npMatchRep", f2(g("+ repeated fragments", "All")$deficit))
add("npExplBT", f0(100 * (1 - g("+ bond types", "All")$deficit / g("Bonds", "All")$deficit)))
add("npExplEl", f0(100 * (1 - g("+ elements", "All")$deficit / g("Bonds", "All")$deficit)))
add("npCovMin", f0(100 * min(md[model != "+ repeated fragments", coverage])))
md100 <- fread("output/natprod/matched_deficits.csv")[min_n == 100 & subset == "All"]
add("npMatchBTHundred", f2(md100[model == "+ bond types", deficit]))
stopifnot(g("+ bond types", "All")$deficit < g("Bonds", "All")$deficit / 3)

# ---- generative test: random molecules differing only in which bonds form ------------
gv <- fread("output/natprod/generative_numbers.csv"); setnames(gv, c("k", "v")); G <- setNames(gv$v, gv$k)
stopifnot(G["gen_n_ok"] == G["gen_n_total"])
add("genN", f0(G["gen_n_ok"])); add("genNpairs", f0(G["gen_n_pairs"]))
add("genGapMean", f1(G["gen_gap_mean"])); add("genGapP", sci(max(G["gen_gap_p"], 1e-300)))
add("genGapLo", f1(G["gen_gap_lo"])); add("genGapHi", f1(G["gen_gap_hi"]))
add("realGapLo", f1(G["real_gap_lo"])); add("realGapHi", f1(G["real_gap_hi"]))
add("genGapForty", f1(G["gen_gap_40"])); add("realGapForty", f1(G["real_gap_40"]))
add("genCrossNP", f0(G["gen_cross_np"])); add("genCrossPC", f0(G["gen_cross_pc"]))
add("realCrossNP", f0(G["real_cross_np"])); add("realCrossPC", f0(G["real_cross_pc"]))
add("genFracTwentyFiveNP", f0(100 * G["gen_frac_25_COCONUT"])); add("genFracTwentyFivePC", f0(100 * G["gen_frac_25_PubChem"]))
add("genFracThirtyNP", f0(100 * G["gen_frac_30_COCONUT"])); add("genFracThirtyPC", f0(100 * G["gen_frac_30_PubChem"]))
add("genBTnp", f1(G["gen_nbt_np"])); add("genBTpc", f1(G["gen_nbt_pc"]))
stopifnot(G["gen_cross_pc"] < G["gen_cross_np"], G["gen_gap_lo"] > 0)
mc <- fread("output/natprod/ma_check.csv")
add("maCheckN", f0(nrow(mc))); add("maCheckSame", f0(100 * mean(mc$AI_ours == mc$AI_rutter)))
add("maCheckOne", f0(100 * mean(abs(mc$AI_ours - mc$AI_rutter) <= 1)))
lm <- fread("output/natprod/large_molecules_numbers.csv"); setnames(lm, c("k", "v")); L <- setNames(lm$v, lm$k)
add("lgSDreal", f1(L["sd_real"])); add("lgSDrand", f1(L["sd_rand"]))
add("lgHSDreal", f2(L["Hsd_real"])); add("lgHSDrand", f2(L["Hsd_rand"]))
add("lgThrReal", f0(100 * L["thr_real"])); add("lgThrRand", f0(100 * L["thr_rand"]))
add("lgThrLow", f0(100 * L["thr_lowH"])); add("lgThrHigh", f0(100 * L["thr_highH"]))

# ---- robustness of the formation regime to the bond score values -------------------
sr <- fread("output/peptides/score_robustness.csv")[N == 1000]
tb <- fread("data/jirasek2026/table1_targets.csv")[role == "directed"]
blo <- min(tb$er_last_mean - tb$er_last_sd); bhi <- max(tb$er_last_mean + tb$er_last_sd)
add("scoreSets", f0(uniqueN(sr$set))); add("scoreRuns", f0(nrow(sr)))
add("scoreERlo", f2(min(sr$ER))); add("scoreERhi", f2(max(sr$ER)))
add("scoreInBand", f0(sum(sr$ER >= blo & sr$ER <= bhi))); add("scoreBelow", f0(sum(sr$ER < blo)))
add("protBandLo", f2(blo)); add("protBandHi", f2(bhi))
stopifnot(all(sr$ER <= bhi))

# ---- write -------------------------------------------------------------------------------
lines <- c("% Generated by code/09_paper_numbers.R -- do not edit by hand.",
           vapply(names(M), function(n) sprintf("\\newcommand{\\%s}{%s}", n, M[[n]]), ""))
writeLines(lines, "numbers.tex")
cat(lines, sep = "\n")
