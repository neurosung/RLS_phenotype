## Tx response

# DA: treated only (Responder vs Non-responder)
tab_DA <- matrix(c(99,58,86,90,
                   4, 0, 3, 2),
                 nrow=2, byrow=TRUE)
colnames(tab_DA) <- paste0("C",1:4)
rownames(tab_DA) <- c("Responder","Non_responder")

fisher.test(tab_DA, simulate.p.value=TRUE, B=200000)

# a2d
tab_a2d <- matrix(c(79,47,69,70,
                    2, 1, 3, 2),
                  nrow=2, byrow=TRUE)
colnames(tab_a2d) <- paste0("C",1:4)
rownames(tab_a2d) <- c("Responder","Non_responder")
fisher.test(tab_a2d, simulate.p.value=TRUE, B=200000)

# iron
tab_iron <- matrix(c(50,31,34,44,
                     13, 8, 4, 11),
                   nrow=2, byrow=TRUE)
colnames(tab_iron) <- paste0("C",1:4)
rownames(tab_iron) <- c("Responder","Non_responder")
fisher.test(tab_iron, simulate.p.value=TRUE, B=200000)



## Treatment course

tab_course <- matrix(c(
14,  5,  5,  9,   # Intermittent
56, 21, 44, 44,   # Stable
41, 27, 39, 36,   # Fluctuating
2,  8,  4,  5    # Refractory
), nrow = 4, byrow = TRUE)

colnames(tab_course) <- paste0("Cluster", 1:4)
rownames(tab_course) <- c("Intermittent","Stable","Fluctuating","Refractory")

# (1) χ² 근사
chisq.test(tab_course, correct = FALSE)

# (2) 희소 셀 고려: Monte Carlo p-value (고정 주변합 순열)
chisq.test(tab_course, simulate.p.value = TRUE, B = 200000)

# (3) Cramér’s V
chi <- chisq.test(tab_course, correct = FALSE)$statistic
n <- sum(tab_course)
V <- sqrt(chi / (n * (min(nrow(tab_course)-1, ncol(tab_course)-1))))
V



# Refractory vs non-Refractory (2x4)
tab_ref <- rbind(
  Refractory     = c(2, 8, 4, 5),
  NonRefractory  = c(111, 53, 88, 89)
)
colnames(tab_ref) <- paste0("Cluster", 1:4)

# Global: Monte Carlo chi-square (fixed margins)
chisq.test(tab_ref, correct = FALSE, simulate.p.value = TRUE, B = 500000)

# Pairwise Fisher + Bonferroni
pairs <- combn(1:4, 2, simplify = FALSE)
out <- lapply(pairs, function(p){
  i <- p[1]; j <- p[2]
  m <- tab_ref[, c(i, j)]
  ft <- fisher.test(m)
  data.frame(
    pair = paste0("C",i," vs C",j),
    OR = unname(ft$estimate),
    p = ft$p.value
  )
})
out <- do.call(rbind, out)
out$p_bonf <- p.adjust(out$p, method = "bonferroni")
out


## PLMI 15 기준 범주화 비교
## (A) PLMI 15 기준 범주화 변수 만들기
library(dplyr)

df_compare2 <- df_compare2 %>%
  mutate(
    PLMI_cat = case_when(
      is.na(PLMI) ~ NA_character_,
      PLMI >= 15  ~ ">=15",
      TRUE        ~ "<15"
    ),
    PLMI_cat = factor(PLMI_cat, levels = c("<15", ">=15"))
  )

## 확인
table(df_compare2$cluster_vars7_nopsqi_k4, df_compare2$PLMI_cat, useNA = "ifany")
prop.table(table(df_compare2$cluster_vars7_nopsqi_k4, df_compare2$PLMI_cat), 1)


## (B) 전체 비교: compareGroups로 p-value 포함 테이블 만들기
library(compareGroups)

res_plmi <- compareGroups(
  cluster_vars7_nopsqi_k4 ~ PLMI_cat,
  data = df_compare2,
  method = 1
)ㄴ

tbl_plmi <- createTable(
  res_plmi,
  show.all = TRUE,
  show.p.overall = TRUE,
  show.p.mul = TRUE
)

tbl_plmi

## export (원하면)
export2word(tbl_plmi, file = "compareGroups_PLMIcat15_vars7_noPSQI_k4.docx")
export2xls(tbl_plmi,  file = "compareGroups_PLMIcat15_vars7_noPSQI_k4.xlsx")


## (C) pairwise comparison (Bonferroni): ">=15" 비율을 cluster 간 비교
tab_plmi <- table(df_compare2$cluster_vars7_nopsqi_k4, df_compare2$PLMI_cat)

pairwise.prop.test(
  x = tab_plmi[, ">=15"],
  n = rowSums(tab_plmi),
  p.adjust.method = "bonferroni"
)
