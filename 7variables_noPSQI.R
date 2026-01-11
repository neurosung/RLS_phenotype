##(0) 엑셀에서 읽기 + 컬럼명 정리 (동일)
library(readxl)

RLSn <- read_excel(
  "F:/Sung/1_Study/J RLS phenotyping/NewCluster/RLSvar.xlsx",
  sheet = "Cluster"
)

names(RLSn) <- trimws(names(RLSn))


##(1) 변수 세트 정의 (7 variables)
vars7_nopsqi <- c(
  "Onset_age",
  "Sex",
  "IRLS",
  "Psychiatric",
  "Painful_symptom",
  "Ferritin",
  "Family_history"
)


##(2) clustering용 데이터 만들기
library(dplyr)

dat_clust7_nopsqi <- RLSn %>%
  select(all_of(vars7_nopsqi)) %>%
  mutate(
    Sex = factor(Sex),
    Psychiatric = factor(Psychiatric, levels = c("No","Yes")),
    Painful_symptom = factor(Painful_symptom, levels = c("No","Yes")),
    Family_history = factor(Family_history, levels = c("No","Yes"))
  )


##(3) mice imputation (기존 방식 유지)
library(mice)

ini  <- mice(dat_clust7_nopsqi, maxit = 0)
meth <- ini$method

meth[c("Onset_age","IRLS","Ferritin")] <- "pmm"
meth[c("Sex","Psychiatric","Painful_symptom","Family_history")] <- "logreg"

set.seed(2025)
imp <- mice(
  dat_clust7_nopsqi,
  m = 1,
  method = meth,
  maxit = 10,
  printFlag = FALSE
)

dat_imp7_nopsqi <- complete(imp, 1)


##(4) Gower + hierarchical clustering
library(cluster)

gower7_nopsqi <- daisy(dat_imp7_nopsqi, metric = "gower")
hc7_nopsqi <- hclust(gower7_nopsqi, method = "ward.D2")

plot(
  hc7_nopsqi,
  cex = 0.6,
  hang = -1,
)


##(5) silhouette (k = 2~10)
k_range <- 2:10

sil7_nopsqi <- sapply(k_range, function(k) {
  cl <- cutree(hc7_nopsqi, k = k)
  mean(silhouette(cl, gower7_nopsqi)[, "sil_width"])
})

data.frame(
  k = k_range,
  mean_silhouette = sil7_nopsqi
)

plot(
  k_range,
  sil7_nopsqi,
  type = "b",
  xlab = "Number of clusters (k)",
  ylab = "Mean silhouette width",
)


##(6) k별 요약 (k = 3~8)
for (k in 3:8) {
  
  cat("\n=============================\n")
  cat("        k =", k, "\n")
  cat("=============================\n")
  
  tmp <- dat_imp7_nopsqi %>%
    mutate(cluster = factor(cutree(hc7_nopsqi, k))) %>%
    group_by(cluster) %>%
    summarise(
      N = n(),
      Onset_age = mean(Onset_age),
      IRLS = mean(IRLS),
      Female = mean(Sex == "F"),
      Psychiatric = mean(Psychiatric == "Yes"),
      Painful = mean(Painful_symptom == "Yes"),
      FHx = mean(Family_history == "Yes"),
      Ferritin = mean(Ferritin),
      .groups = "drop"
    )
  
  print(tmp)
}


##(7) compare 시트에 k = 4 cluster 붙이기
library(openxlsx)

cluster_k4 <- factor(cutree(hc7_nopsqi, k = 4))

infile <- "F:/Sung/1_Study/J RLS phenotyping/NewCluster/RLSvar.xlsx"

df_compare <- read_excel(
  infile,
  sheet = "compare"
) %>% as.data.frame()

if (nrow(df_compare) != length(cluster_k4)) {
  stop("행 개수 불일치 → ID로 join 필요")
}

df_compare2 <- df_compare %>%
  mutate(cluster_vars7_nopsqi_k4 = cluster_k4)

outfile <- "F:/Sung/1_Study/J RLS phenotyping/NewCluster/RLSvar_with_vars7_noPSQI_k4_in_compare.xlsx"

wb <- loadWorkbook(infile)
if ("compare" %in% names(wb)) removeWorksheet(wb, "compare")
addWorksheet(wb, "compare")
writeData(wb, sheet = "compare", x = df_compare2)
saveWorkbook(wb, outfile, overwrite = TRUE)

cat("완료! 저장 위치:", outfile, "\n")


##(8) compareGroups (k = 4)
library(compareGroups)

df_compare2 <- df_compare2 %>%
  mutate(cluster_vars7_nopsqi_k4 = factor(cluster_vars7_nopsqi_k4))

fml_k4 <- cluster_vars7_nopsqi_k4 ~ .

res_k4 <- compareGroups(
  fml_k4,
  data = df_compare2,
  method = 1
)

tbl_k4 <- createTable(
  res_k4,
  show.all = TRUE,
  show.p.overall = TRUE,
  show.p.trend = TRUE,
  show.p.mul = TRUE,
  digits = 1
)

tbl_k4

export2word(tbl_k4, file = "compareGroups_vars7_noPSQI_k4.docx")
export2xls(tbl_k4,  file = "compareGroups_vars7_noPSQI_k4.xlsx")
