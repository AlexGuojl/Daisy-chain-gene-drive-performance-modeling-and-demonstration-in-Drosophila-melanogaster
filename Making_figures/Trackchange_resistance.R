#explore change of embryo resistance rate

df_emb <-  read.csv("/Users/alexgjl/Desktop/gene_drive/modeling/Daisy_drives/Daisy_PAN/add_for_revision/explore_emb_suppression/emb_data_0920.csv",
                    stringsAsFactors=F, header=F)
emb_GL <-  read.csv("/Users/alexgjl/Desktop/gene_drive/modeling/Daisy_drives/Daisy_PAN/add_for_revision/explore_GLemb_suppression/emb_data_0920GL.csv",
                       stringsAsFactors=F, header=F)

df_emb <- df_emb[-1,]
df_emb$V13<-as.numeric(df_emb$V13)
df_emb0<- filter(df_emb,df_emb$V13 == 0)
df_emb1<- filter(df_emb,df_emb$V13 == 1)

df_emb0 <- df_emb0[,-1]
df_emb1 <- df_emb1[,-1]

block_size <- 13
v_num <- as.numeric(sub("^V", "", colnames(df_emb0)))

pop_cols <- which(v_num %% 13 == 3)
freq_dr2_cols <- which(v_num %% 13 == 5)
freq_dr3_cols <- which(v_num %% 13 == 6)
freq_r12_cols <- which(v_num %% 13 == 7)
freq_r13_cols <- which(v_num %% 13 == 8)
freq_r22_cols <- which(v_num %% 13 == 9)
freq_r23_cols <- which(v_num %% 13 == 10)

df0_pop      <- df_emb0[, pop_cols, drop = FALSE]
df0_freq_dr2 <- df_emb0[, freq_dr2_cols, drop = FALSE]
df0_freq_dr3 <- df_emb0[, freq_dr3_cols, drop = FALSE]
df0_freq_r12 <- df_emb0[, freq_r12_cols, drop = FALSE]
df0_freq_r22 <- df_emb0[, freq_r22_cols, drop = FALSE]
df0_freq_r13 <- df_emb0[, freq_r13_cols, drop = FALSE]
df0_freq_r23 <- df_emb0[, freq_r23_cols, drop = FALSE]

df0_pop <- data.frame(lapply(df0_pop, as.numeric))
df0_pop[is.na(df0_pop)] <- 0

df0_freq_dr2 <- data.frame(lapply(df0_freq_dr2, as.numeric))
df0_freq_dr2[is.na(df0_freq_dr2)] <- 1

df0_freq_dr3 <- data.frame(lapply(df0_freq_dr3, as.numeric))
df0_freq_dr3[is.na(df0_freq_dr3)] <- 1

df0_freq_r12 <- data.frame(lapply(df0_freq_r12, as.numeric))
df0_freq_r12[is.na(df0_freq_r12)] <- 0

df0_freq_r22 <- data.frame(lapply(df0_freq_r22, as.numeric))
df0_freq_r22[is.na(df0_freq_r22)] <- 0

df0_freq_r13 <- data.frame(lapply(df0_freq_r13, as.numeric))
df0_freq_r13[is.na(df0_freq_r13)] <- 0

df0_freq_r23 <- data.frame(lapply(df0_freq_r23, as.numeric))
df0_freq_r23[is.na(df0_freq_r23)] <- 0

df_long_0 <- data.frame(
  index = 1:50,
  pop = colMeans(df0_pop),
  freq_dr2 = colMeans(df0_freq_dr2),
  freq_dr3 = colMeans(df0_freq_dr3),
  freq_r12 = colMeans(df0_freq_r12),
  freq_r22 = colMeans(df0_freq_r22),
  freq_r13 = colMeans(df0_freq_r13),
  freq_r23 = colMeans(df0_freq_r23)
)



df1_pop      <- df_emb1[, pop_cols, drop = FALSE]
df1_freq_dr2 <- df_emb1[, freq_dr2_cols, drop = FALSE]
df1_freq_dr3 <- df_emb1[, freq_dr3_cols, drop = FALSE]
df1_freq_r12 <- df_emb1[, freq_r12_cols, drop = FALSE]
df1_freq_r22 <- df_emb1[, freq_r22_cols, drop = FALSE]
df1_freq_r13 <- df_emb1[, freq_r13_cols, drop = FALSE]
df1_freq_r23 <- df_emb1[, freq_r23_cols, drop = FALSE]

df1_pop <- data.frame(lapply(df1_pop, as.numeric))
df1_pop[is.na(df1_pop)] <- 0

df1_freq_dr2 <- data.frame(lapply(df1_freq_dr2, as.numeric))
df1_freq_dr2[is.na(df1_freq_dr2)] <- 1

df1_freq_dr3 <- data.frame(lapply(df1_freq_dr3, as.numeric))
df1_freq_dr3[is.na(df1_freq_dr3)] <- 1

df1_freq_r12 <- data.frame(lapply(df1_freq_r12, as.numeric))
df1_freq_r12[is.na(df1_freq_r12)] <- 0

df1_freq_r22 <- data.frame(lapply(df1_freq_r22, as.numeric))
df1_freq_r22[is.na(df1_freq_r22)] <- 0

df1_freq_r13 <- data.frame(lapply(df1_freq_r13, as.numeric))
df1_freq_r13[is.na(df1_freq_r13)] <- 0

df1_freq_r23 <- data.frame(lapply(df1_freq_r23, as.numeric))
df1_freq_r23[is.na(df1_freq_r23)] <- 0

df_long_1 <- data.frame(
  index = 1:50,
  pop = colMeans(df1_pop),
  freq_dr2 = colMeans(df1_freq_dr2),
  freq_dr3 = colMeans(df1_freq_dr3),
  freq_r12 = colMeans(df1_freq_r12),
  freq_r22 = colMeans(df1_freq_r22),
  freq_r13 = colMeans(df1_freq_r13),
  freq_r23 = colMeans(df1_freq_r23)
)
df_long_0$emb_res<- rep(0,)
df_long_1$emb_res<- rep(1,)
df_emb_freq <- rbind(df_long_0,df_long_1)
df_emb_freq$generation <- df_emb_freq$index
#在
df_emb_freq<- filter(df_emb_freq,df_emb_freq$generation >9)

p1 <- ggplot(
  df_emb_freq,
  aes(x = generation, y = pop)
) +
  geom_line(linewidth = 1) +
 
  labs(
    x = "Generation",
    y = "Population"
  ) +
  facet_wrap(
    ~ emb_res,
    ncol = 1,
    labeller = labeller(
      emb_res = c(
        `0` = "Embryo Resistance Rate = 0",
        `1` = "Embryo Resistance Rate = 1"
      )
    )
  ) +
  theme_classic() +
  theme(
    legend.position = "none"
  )

p1

############################################################
#track dr2 / r12 / r22
############################################################

df_freq_2 <- df_emb_freq %>%
  select(emb_res, generation, freq_dr2,  freq_r22) %>%
  pivot_longer(
    cols = c(freq_dr2, freq_r22),
    names_to = "type",
    values_to = "frequency"
  )
df_freq_2$type[which(df_freq_2$type == "freq_dr2")] <- "Daisy-chain Cas9 element"
df_freq_2$type[which(df_freq_2$type == "freq_r22")] <- "Daisy-chain resistance allele"

p2 <- ggplot(
  df_freq_2,
  aes(x = generation, y = frequency, color = type)
) +
  geom_line(linewidth = 1) +
  
  labs(
    x = "Generation",
    y = "Frequency",
    color = NULL
  ) +
  facet_wrap(
    ~ emb_res,
    ncol = 1,
    labeller = labeller(
      emb_res = c(
        `0` = "Embryo Resistance Rate = 0",
        `1` = "Embryo Resistance Rate = 1"
      )
    )
  ) +
  theme_classic()
p2

############################################################
#track dr3 / r13 / r23
############################################################

df_freq_3 <- df_emb_freq %>%
  select(emb_res, generation, freq_dr3, freq_r23) %>%
  pivot_longer(
    cols = c(freq_dr3, freq_r23),
    names_to = "type",
    values_to = "frequency"
  )
df_freq_3$type[which(df_freq_3$type == "freq_dr3")] <- "Homing suppression drive"
df_freq_3$type[which(df_freq_3$type == "freq_r23")] <- "Resistance allele"




p3 <- ggplot(
  df_freq_3,
  aes(x = generation, y = frequency, color = type)
) +
  geom_line(linewidth = 1) +
  
  labs(
    x = "Generation",
    y = "Frequency",
    color = NULL
  ) +
  facet_wrap(
    ~ emb_res,
    ncol = 1,
    labeller = labeller(
      emb_res = c(
        `0` = "Embryo Resistance Rate = 0",
        `1` = "Embryo Resistance Rate = 1"
      )
    )
  ) +
  theme_classic()
p3







############################################################      GLRUN      ####################################################################################
#####################################################################################################################################################################



emb_GL <- emb_GL[-1,]
emb_GL$V13<-as.numeric(emb_GL$V13)
emb_GL0<- filter(emb_GL,emb_GL$V13 == 0)
emb_GL1<- filter(emb_GL,emb_GL$V13 == 1)

emb_GL0 <- emb_GL0[,-1]
emb_GL1 <- emb_GL1[,-1]

block_size <- 13
v_num <- as.numeric(sub("^V", "", colnames(emb_GL0)))

genetic_load <- which(v_num %% 13 == 11)
glfreq_dr2_cols <- which(v_num %% 13 == 5)
glfreq_dr3_cols <- which(v_num %% 13 == 6)
glfreq_r12_cols <- which(v_num %% 13 == 7)
glfreq_r13_cols <- which(v_num %% 13 == 8)
glfreq_r22_cols <- which(v_num %% 13 == 9)
glfreq_r23_cols <- which(v_num %% 13 == 10)

df0_gl   <- emb_GL0[, genetic_load, drop = FALSE]
df0_gl_dr2 <- emb_GL0[, glfreq_dr2_cols, drop = FALSE]
df0_gl_dr3 <- emb_GL0[, glfreq_dr3_cols, drop = FALSE]
df0_gl_r12 <- emb_GL0[, glfreq_r12_cols, drop = FALSE]
df0_gl_r22 <- emb_GL0[, glfreq_r22_cols, drop = FALSE]
df0_gl_r13 <- emb_GL0[, glfreq_r13_cols, drop = FALSE]
df0_gl_r23 <- emb_GL0[, glfreq_r23_cols, drop = FALSE]

df0_gl <- data.frame(lapply(df0_gl, as.numeric))
df0_gl_dr2 <- data.frame(lapply(df0_gl_dr2, as.numeric))
df0_gl_dr3 <- data.frame(lapply(df0_gl_dr3, as.numeric))
df0_gl_r12 <- data.frame(lapply(df0_gl_r12, as.numeric))
df0_gl_r22 <- data.frame(lapply(df0_gl_r22, as.numeric))
df0_gl_r13 <- data.frame(lapply(df0_gl_r13, as.numeric))
df0_gl_r23 <- data.frame(lapply(df0_gl_r23, as.numeric))

df_long_gl0 <- data.frame(
  index = 1:50,
  GL = colMeans(df0_gl),
  freq_dr2 = colMeans(df0_gl_dr2),
  freq_dr3 = colMeans(df0_gl_dr3),
  freq_r12 = colMeans(df0_gl_r12),
  freq_r22 = colMeans(df0_gl_r22),
  freq_r13 = colMeans(df0_gl_r13),
  freq_r23 = colMeans(df0_gl_r23)
)


df1_gl   <- emb_GL1[, genetic_load, drop = FALSE]
df1_gl_dr2 <- emb_GL1[, glfreq_dr2_cols, drop = FALSE]
df1_gl_dr3 <- emb_GL1[, glfreq_dr3_cols, drop = FALSE]
df1_gl_r12 <- emb_GL1[, glfreq_r12_cols, drop = FALSE]
df1_gl_r22 <- emb_GL1[, glfreq_r22_cols, drop = FALSE]
df1_gl_r13 <- emb_GL1[, glfreq_r13_cols, drop = FALSE]
df1_gl_r23 <- emb_GL1[, glfreq_r23_cols, drop = FALSE]

df1_gl <- data.frame(lapply(df1_gl, as.numeric))
df1_gl_dr2 <- data.frame(lapply(df1_gl_dr2, as.numeric))
df1_gl_dr3 <- data.frame(lapply(df1_gl_dr3, as.numeric))
df1_gl_r12 <- data.frame(lapply(df1_gl_r12, as.numeric))
df1_gl_r22 <- data.frame(lapply(df1_gl_r22, as.numeric))
df1_gl_r13 <- data.frame(lapply(df1_gl_r13, as.numeric))
df1_gl_r23 <- data.frame(lapply(df1_gl_r23, as.numeric))

df_long_gl1 <- data.frame(
  index = 1:50,
  GL = colMeans(df1_gl),
  freq_dr2 = colMeans(df1_gl_dr2),
  freq_dr3 = colMeans(df1_gl_dr3),
  freq_r12 = colMeans(df1_gl_r12),
  freq_r22 = colMeans(df1_gl_r22),
  freq_r13 = colMeans(df1_gl_r13),
  freq_r23 = colMeans(df1_gl_r23)
)

df_long_gl0$emb_res<- rep(0,)
df_long_gl1$emb_res<- rep(1,)
df_emb_freq_gl <- rbind(df_long_gl0,df_long_gl1)
df_emb_freq_gl$generation <- df_emb_freq_gl$index

df_emb_freq_gl<- filter(df_emb_freq_gl,df_emb_freq_gl$generation >9)


p4 <- ggplot(
  df_emb_freq_gl,
  aes(x = generation, y = GL)
) +
  geom_line(linewidth = 1) +
 
  labs(
    x = "Generation",
    y = "Genetic load"
  ) +
  facet_wrap(
    ~ emb_res,
    ncol = 1,
    labeller = labeller(
      emb_res = c(
        `0` = "Embryo Resistance Rate = 0",
        `1` = "Embryo Resistance Rate = 1"
      )
    )
  ) +
  theme_classic() +
  theme(
    legend.position = "none"
  )

p4

############################################################
# 第二张：dr2 / r12 / r22
############################################################

df_freq_2_gl <- df_emb_freq_gl %>%
  select(generation,emb_res, GL, freq_dr2,  freq_r22) %>%
  pivot_longer(
    cols = c(freq_dr2, freq_r22),
    names_to = "type",
    values_to = "frequency"
  )
df_freq_2_gl$type[which(df_freq_2_gl$type == "freq_dr2")] <- "Daisy-chain Cas9 element"
df_freq_2_gl$type[which(df_freq_2_gl$type == "freq_r22")] <- "Daisy-chain resistance allele"

p5 <- ggplot(
  df_freq_2_gl,
  aes(x = generation, y = frequency, color = type)
) +
  geom_line(linewidth = 1) +
 
  labs(
    x = "Generation",
    y = "Frequency",
    color = NULL
  ) +
  facet_wrap(
    ~ emb_res,
    ncol = 1,
    labeller = labeller(
      emb_res = c(
        `0` = "Embryo Resistance Rate = 0",
        `1` = "Embryo Resistance Rate = 1"
      )
    )
  ) +
  theme_classic()
p5

############################################################
# track：dr3 / r13 / r23
############################################################

df_freq_3_gl <- df_emb_freq_gl %>%
  select(emb_res, generation, freq_dr3, freq_r23) %>%
  pivot_longer(
    cols = c(freq_dr3, freq_r23),
    names_to = "type",
    values_to = "frequency"
  )
df_freq_3_gl$type[which(df_freq_3_gl$type == "freq_dr3")] <- "Homing suppression drive"
df_freq_3_gl$type[which(df_freq_3_gl$type == "freq_r23")] <- "Resistance allele"




p6 <- ggplot(
  df_freq_3_gl,
  aes(x = generation, y = frequency, color = type)
) +
  geom_line(linewidth = 1) +
  
  labs(
    x = "Generation",
    y = "Frequency",
    color = NULL
  ) +
  facet_wrap(
    ~ emb_res,
    ncol = 1,
    labeller = labeller(
      emb_res = c(
        `0` = "Embryo Resistance Rate = 0",
        `1` = "Embryo Resistance Rate = 1"
      )
    )
  ) +
  theme_classic()

p1
p4

p2
p5

p3
p6

p2 <- ggplot(
  df_freq_2,
  aes(
    x = generation,
    y = frequency,
    color = type,
    linetype = factor(emb_res),
    group = interaction(type, emb_res)
  )
) +
  geom_line(linewidth = 1) +
  scale_linetype_manual(
    values = c("0" = "solid", "1" = "dashed"),
    labels = c("0" = "0", "1" = "1")
  ) +
  labs(
    x = "Generation",
    y = "Frequency",
    color = NULL,
    linetype = "Embryo resistance rate"
  ) +
  theme_classic()

p2


#parameter_varied$varied_parameter <- parameter_varied$V9
p3 <- ggplot(
  df_freq_3,
  aes(
    x = generation,
    y = frequency,
    color = type,
    linetype = factor(emb_res),
    group = interaction(type, emb_res)
  )
) +
  geom_line(linewidth = 1) +
  scale_linetype_manual(
    values = c("0" = "solid", "1" = "dashed"),
    labels = c("0" = "0", "1" = "1")
  ) +
  labs(
    x = "Generation",
    y = "Frequency",
    color = NULL,
    linetype = "Embryo resistance rate"
  ) +
  theme_classic()

p3


p5 <- ggplot(
  df_freq_2_gl,
  aes(
    x = generation,
    y = frequency,
    color = type,
    linetype = factor(emb_res),
    group = interaction(type, emb_res)
  )
) +
  geom_line(linewidth = 1) +
  scale_linetype_manual(
    values = c("0" = "solid", "1" = "dashed"),
    labels = c("0" = "0", "1" = "1")
  ) +
  labs(
    x = "Generation",
    y = "Frequency",
    color = NULL,
    linetype = "Embryo resistance rate"
  ) +
  theme_classic()

p5
p6 <- ggplot(
  df_freq_3_gl,
  aes(
    x = generation,
    y = frequency,
    color = type,
    linetype = factor(emb_res),
    group = interaction(type, emb_res)
  )
) +
  geom_line(linewidth = 1) +
  scale_linetype_manual(
    values = c("0" = "solid", "1" = "dashed"),
    labels = c("0" = "0", "1" = "1")
  ) +
  labs(
    x = "Generation",
    y = "Frequency",
    color = NULL,
    linetype = "Embryo resistance rate"
  ) +
  theme_classic()

p6


p1 <- ggplot(
  df_emb_freq,
  aes(
    x = generation,
    y = pop,
    linetype = factor(emb_res),
    group = emb_res
  )
) +
  geom_line(
    linewidth = 1.2,
    color = "black"
  ) +
  scale_linetype_manual(
    values = c("0" = "solid", "1" = "dashed"),
    labels = c(
      "0" = "Embryo resistance rate = 0",
      "1" = "Embryo resistance rate = 1"
    )
  ) +
  labs(
    x = "Generation",
    y = "Population Size",
    linetype = NULL
  ) +
  theme_classic() +
  theme(
    axis.title = element_text(size = 18),
    axis.text = element_text(size = 15),
    legend.text = element_text(size = 13),
    legend.position = "bottom"
  )

p1 <- p1 + coord_cartesian(xlim = c(10, 30))
p1
p4 <- ggplot(
  df_emb_freq_gl,
  aes(
    x = generation,
    y = GL,
    linetype = factor(emb_res),
    group = emb_res
  )
) +
  geom_line(
    linewidth = 1.2,
    color = "black"
  ) +
  scale_linetype_manual(
    values = c("0" = "solid", "1" = "dashed"),
    labels = c(
      "0" = "Embryo resistance rate = 0",
      "1" = "Embryo resistance rate = 1"
    )
  ) +
  labs(
    x = "Generation",
    y = "Genetic Load",
    linetype = NULL
  ) +
  theme_classic() +
  theme(
    axis.title = element_text(size = 18),
    axis.text = element_text(size = 15),
    legend.text = element_text(size = 13),
    legend.position = "bottom"
  )

p4 <- p4 + coord_cartesian(xlim = c(10, 30))
p14 <- p1 / p4 +
  plot_layout(
    ncol = 1,
    heights = c(1, 1),
    guides = "collect"
  ) &
  theme(
    legend.position = "bottom"
  )

p14


p2<- p2 +
  theme(
    axis.title = element_text(size = 18),
    axis.text = element_text(size = 15),
    strip.text = element_text(size = 16),
    legend.text = element_text(size = 14),
    legend.title = element_text(size = 15)
  )+xlim(10,30)
p2

p3<- p3 +
  theme(
    axis.title = element_text(size = 18),
    axis.text = element_text(size = 15),
    strip.text = element_text(size = 16),
    legend.text = element_text(size = 14),
    legend.title = element_text(size = 15)
  )+xlim(10,30)
p5<- p5 +
  theme(
    axis.title = element_text(size = 18),
    axis.text = element_text(size = 15),
    strip.text = element_text(size = 16),
    legend.text = element_text(size = 14),
    legend.title = element_text(size = 15)
  )+xlim(10,30)
p6<- p6 +
  theme(
    axis.title = element_text(size = 18),
    axis.text = element_text(size = 15),
    strip.text = element_text(size = 16),
    legend.text = element_text(size = 14),
    legend.title = element_text(size = 15)
  )+xlim(10,30)
p6

p1 <- p1 + theme(legend.position = "none")
p1
p2 <- p2 + theme(legend.position = "none")
p3 <- p3 + theme(legend.position = "none")
p4 <- p4 + theme(legend.position = "none")
p5 <- p5 + theme(legend.position = "none")
p6 <- p6 + theme(legend.position = "none")


p_all <- wrap_plots(
  p1, p2, p3,
  p4, p5, p6,
  ncol = 3,
  nrow = 2,
  byrow = TRUE
) +
  plot_layout(
    widths = c(1, 1, 1),
    heights = c(1, 1)
  ) &
  theme(
    legend.position = "none",
    axis.title = element_text(size = 16),
    axis.text = element_text(size = 13),
    axis.line = element_line(linewidth = 0.7),
    axis.ticks = element_line(linewidth = 0.7),
    plot.margin = margin(12, 15, 12, 15)
  )

p_all

p_all


