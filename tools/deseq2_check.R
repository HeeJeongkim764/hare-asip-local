#!/usr/bin/env Rscript
# DESeq2 확인: ~ individual + stage (개체 효과를 넣은 짝지은 설계)
# 입력: run_asip.py --steps expression 이 남긴 counts_symbol_<name>.tsv, samples_<name>.tsv
#   Rscript tools/deseq2_check.R <results_dir> <name> <early_stage> <late_stage> [제외할 개체,쉼표로]
# 결과 log2FoldChange = log2(late / early) → 음수면 초기에 더 높음 (run_asip.py 와 같은 방향)
# 주의: 기호로 합친 RSEM expected_count 를 반올림해 넣는다(tximport 의 길이 보정은 쓰지 않음).
suppressPackageStartupMessages(library(DESeq2))
a <- commandArgs(trailingOnly = TRUE)
res_dir <- a[1]; nm <- a[2]; early <- a[3]; late <- a[4]
excl <- if (length(a) >= 5) strsplit(a[5], ",")[[1]] else character(0)

cts <- read.delim(file.path(res_dir, "tables", paste0("counts_symbol_", nm, ".tsv")), row.names = 1, check.names = FALSE)
sh <- read.delim(file.path(res_dir, "tables", paste0("samples_", nm, ".tsv")), colClasses = "character")
sh <- sh[sh$stage %in% c(early, late) & !(sh$individual %in% excl), ]
both <- names(which(table(sh$individual) == 2))
sh <- sh[sh$individual %in% both, ]
cts <- round(as.matrix(cts[, sh$sample]))
sh$stage <- factor(sh$stage, levels = c(early, late))
sh$individual <- factor(sh$individual)
dds <- DESeqDataSetFromMatrix(cts, colData = sh, design = ~ individual + stage)
dds <- dds[rowMeans(counts(dds)) >= 10, ]
dds <- DESeq(dds, quiet = TRUE)
r <- results(dds, contrast = c("stage", late, early))
out <- as.data.frame(r[order(r$pvalue), ])
# 개체를 뺀 민감도 실행은 파일 이름에 표시해 본 분석 결과를 덮어쓰지 않게 한다
tag <- if (length(excl)) paste0("_minus_", paste(excl, collapse = "_")) else ""
write.table(cbind(gene = rownames(out), out), file.path(res_dir, "tables", paste0("deseq2_", nm, tag, ".tsv")),
            sep = "\t", quote = FALSE, row.names = FALSE)
cat(sprintf("개체 %d마리, 유전자 %d개, 대비 %s vs %s (log2FC = log2(%s/%s))\n",
            length(both), nrow(dds), late, early, late, early))
for (g in c("ASIP")) if (g %in% rownames(r)) {
  x <- r[g, ]
  cat(sprintf("%s: log2FC %.2f (SE %.2f), p = %.3g, padj = %.3g, 전체 유전자 중 순위 %d/%d\n", g,
              x$log2FoldChange, x$lfcSE, x$pvalue, x$padj, which(rownames(out) == g), nrow(out)))
}
