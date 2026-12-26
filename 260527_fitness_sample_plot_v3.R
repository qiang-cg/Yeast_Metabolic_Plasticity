setwd("E:\\2024-2026\\Plasticity\\Metabolic_scripts_data\\0. Fitness")
library(xlsx)
library(stringr)
library(ggplot2)
library(svglite)
library(RColorBrewer)
library(tidyr)
library(dplyr)
library(patchwork)

############A function that read my input data and generate a vector#################
XuFind<-function(x,direction){
  y=vector()
  ro<-dim(x)[1]#number of row
  co<-dim(x)[2]#number of column
  if(direction==2){#horizontal screening
    for (i in 1:co){
      for (j in 1:ro){
        if((x[j,i]!="")&(!is.na(x[j,i]))){
          y=append(y,x[j,i])
        }
      }
    }
  }
  else{
    for (j in 1:ro){#vertical screening
      for (i in 1:co){
        if((x[j,i]!="")&(!is.na(x[j,i]))){
          y=append(y,x[j,i])
        }
      }
    }
  }
  return(y)
}

############################standard curve################################
#input standard curve
std.curve <- read.csv(file="StandardCurve0706.csv")
names(std.curve)<-c("Bioteck660","Cell_number")

#correct for non-linearity of OD to cell number conversion
#the degree of freedom
the.df <- 4
#fit smoothing spline
OD_cell.spline <- smooth.spline(std.curve$Bioteck660,std.curve$Cell_number,df=the.df)

pred <- predict(OD_cell.spline, std.curve$Bioteck660)$y
resid <- std.curve$Cell_number - pred 
z_resid <- scale(resid)
outliners <- which(abs(z_resid) > 2)

std.curve_clean <- std.curve[-outliners,]
OD_cell.spline_clean <- smooth.spline(std.curve_clean$Bioteck660, std.curve_clean$Cell_number, df=the.df)

plot(
  std.curve$Bioteck660, std.curve$Cell_number, 
  col='red', pch=16,
  main='OD vs Cell Number', 
  xlab='Bioteck660', ylab='Cell Number', 
  xlim=range(std.curve$Bioteck660),
  ylim=range(std.curve$Cell_number)
  # xlim=range(c(std.curve$Bioteck660, std.curve1$Bioteck660)),
  # ylim=range(c(std.curve$Cell_number, std.curve1$Cell_number))
)

par(new=TRUE)
plot(
  std.curve$Bioteck660[outliners], std.curve$Cell_number[outliners], 
  col='gray', pch=16,
  main='OD vs Cell Number', 
  xlab='Bioteck660', ylab='Cell Number', 
  xlim=range(std.curve$Bioteck660),
  ylim=range(std.curve$Cell_number)
)

lines(OD_cell.spline_clean, col='red')
lines(OD_cell.spline, col='gray')


######################################################################
###calculate fitness

fitness_cal <- function(od_file="FitnessTurn9.xlsx",
                        strain_file="D_strains_A_T9.csv",
                        rep_file="D_replicate_9.csv",
                        medium_files="D_Medium.csv",
                        blank_name="NO",
                        predict_model=OD_cell.spline_clean,
                        sample_name=NULL,
                        control="O",
                        control_blank="NO",
                        spar_value=0.5){
  
  Data <- read.xlsx(file=od_file, sheetIndex = 2)
  names(Data)[1]<-"Time"
  Data["Time"]<-seq(1,nrow(Data),1)*(1/6)

  #strain name in the competition
  Strain.raw<-read.csv(strain_file,stringsAsFactors=FALSE)
  Strain.raw<-Strain.raw[,-1]

  #Replicate name in the competition
  Rep.raw<-read.csv(rep_file,stringsAsFactors=FALSE)
  Rep.raw<-Rep.raw[,-1]

  #Medium name in the competition
  Medium.raw<-read.csv(medium_files,stringsAsFactors=FALSE)
  Medium.raw<-Medium.raw[,-1]

  Strain<-XuFind(Strain.raw,1)
  Rep<-XuFind(Rep.raw,1)
  Medium<- XuFind(Medium.raw,1)

  names(Data)[-1] <- Strain

  ###correct the data
  blank_data <- rowMeans(Data[,names(Data) %in% blank_name])
  blank_data_control <- rowMeans(Data[,names(Data) %in% control_blank])
  
  ###only keep the samples needed
  sample_info <- data.frame(Strain=Strain, Rep=Rep, Medium=Medium)
  if(!is.null(sample_name)){
    sample_kept <- Strain[grep(paste(paste(sample_name,"A",sep=""), paste(sample_name,"P",sep=""),
      sep="|"), Strain)]
    Data_kept <- Data[,names(Data) %in% c(sample_kept, control)]
    sample_info <- sample_info[sample_info$Strain %in% c(sample_kept, control),]
  }else{
    Data_kept <- Data[,-c(1,grep("NO|X", names(Data)))]
    sample_info <- sample_info[-grep("NO|X", sample_info$Strain),]
  } 

  Data_corrected <- Data_kept
  Data_corrected[,-grep(control, names(Data_corrected))] <- Data_corrected[,-grep(control, names(Data_corrected))]  - blank_data
  Data_corrected[,grep(control, names(Data_corrected))] <- Data_corrected[,grep(control, names(Data_corrected))]  - blank_data_control

  #using smoothing spline to predict cell number from od660
  Cali_DT <- predict(predict_model, Data_corrected)$y

  #if it is smaller than 0, make them 0
  Cali_DT[Cali_DT<=0]<-0.0001
  
  SMO_Cali_DT <- Cali_DT
  # 对每一列做 spline smoothing
  for(j in 1:ncol(Cali_DT)){
    SMO_Cali_DT[,j] <- smooth.spline(Data$Time, spar=spar_value, Cali_DT[,j])$y ###spar 
  }
  
  par(mfcol=c(1,2))
  matplot(Data$Time, Cali_DT, type = "l", lty = 1,col = rainbow(ncol(Cali_DT)),
          xlab = "Time",ylab = "Cell number", main = "All growth curves")
  matplot(Data$Time, SMO_Cali_DT, type = "l", lty = 1,col = rainbow(ncol(Cali_DT)),
          xlab = "Time",ylab = "Cell number", main = "All growth curves")
  
  ###
  C_SMO_Cali_DT <- log(SMO_Cali_DT)

  #calculate r
  r<-C_SMO_Cali_DT
  for (i in 1:nrow(r)){
    N1<-C_SMO_Cali_DT[i+12,]
    N2<-C_SMO_Cali_DT[i,]
    #r[i,]<-(N1-N2)/(60/30)
    r[i,]<-(N1-N2)/2
  }

  r[r > 1] <- 1
  r[r < 0] <- 0
  Time_r <- Data$Time[1:nrow(r)]
  
  ##only pick cell number >= cell_number_th
  cell_number_th=0.5
  r_high <- r
  for(j in 1:ncol(r_high)){
    for(i in 1:nrow(r_high)){
      n_start <- SMO_Cali_DT[i, j]
      n_end   <- SMO_Cali_DT[i+12, j]
    
     if(is.na(n_start) | is.na(n_end) | n_start <= cell_number_th | n_end <= cell_number_th){
        r_high[i, j] <- NA
      }
    }
  }

  T5<-apply(r_high,2,function(x) x[order(-x)[3:8]])
  TD<-apply(T5,2,function(x) log(2)/x)
  meanT5<-apply(T5,2,mean) #mean growth rate
  meanDT<-apply(TD,2,mean) # mean doubling time

  final <- data.frame("GrowthRate"=meanT5,"DoublingTime"=meanDT, 
                    "initialcn"=as.numeric(SMO_Cali_DT[12,]))
  final <- cbind(sample_info, final)

  final <- final[order(final$Strain,final$Medium,final$Rep),]#re-order the dataframe

  ###calculate relative fitness
  control_gr <- final$GrowthRate[which(final$Strain == control)]
  control_gr_mean <- mean(control_gr)

  fitness <- sapply(final$GrowthRate, function(x){
    f <- 2^((x/control_gr_mean)-1)
    return(f)
  })
  
  final$RelativeFitness <- fitness 
  #return(final)

  #average growth curve and growth rate of replicate
  list_gr <- list()
  for(s in unique(sample_info$Strain)){
    col_id <- grep(s, names(SMO_Cali_DT))
    df_tmp <- data.frame(strain = rep(s, nrow(SMO_Cali_DT)),
                         time = Data$Time,
                         cell_number = rowMeans(SMO_Cali_DT[,col_id]), 
                         growth_rate = rowMeans(r[,col_id]))
    list_gr[[s]] <- df_tmp
  }
  growth <- do.call(rbind, list_gr)
  
  output_list <- list()
  output_list[["fitness"]] <- final
  output_list[["growth"]] <- growth 

  return(output_list)
}  


##################################################################
### calculate fitness and exclude the unreasonable data

Plate1 <- fitness_cal(od_file="FitnessTurn1.xlsx",
                        strain_file="D_strains_A_T1.csv",
                        rep_file="D_replicate_A.csv",
                        medium_files="D_Medium.csv",
                        blank_name="NO",
                        predict_model=OD_cell.spline_clean,
                        sample_name=NULL,
                        control="O",
                        spar_value=0.5)

fitness1 <- Plate1$fitness

fitness1$plate <- "plate1"
fitness1$env <- str_split(fitness1$Strain, "A|P", simplify=TRUE)[,1]

ggplot(data=fitness1, aes(x=Strain, y=RelativeFitness, col=Strain)) +
  geom_point() +
  theme_bw() +
  facet_wrap(~env, scale="free_x")
fitness1 <- subset(fitness1, env != "E2")

O1 <- subset(fitness1, Strain=="O")
fitness1p <- subset(fitness1, Strain!="O")
for(e in unique(fitness1p$env)){
  fitness1p <- rbind(fitness1p, O1)
  fitness1p$env[fitness1p$env == "O"] <- e
}

###
Plate2 <- fitness_cal(od_file="FitnessTurn2.xlsx",
                        strain_file="D_strains_A_T2.csv",
                        rep_file="D_replicate_A.csv",
                        medium_files="D_Medium.csv",
                        blank_name="NO",
                        predict_model=OD_cell.spline_clean,
                        sample_name=NULL,
                        control="O",
                        spar_value=0.5)

fitness2 <- Plate2$fitness
fitness2$plate <- "plate2"
fitness2$env <- str_split(fitness2$Strain, "A|P", simplify=TRUE)[,1]

ggplot(data=fitness2, aes(x=Strain, y=RelativeFitness, col=Strain)) +
  geom_point() +
  theme_bw() +
  facet_wrap(~env, scale="free_x")

fitness2 <- subset(fitness2, env!="E7" & env!="E8")

O2 <- subset(fitness2, Strain=="O")
fitness2p <- subset(fitness2, Strain!="O")
for(e in unique(fitness2p$env)){
  fitness2p <- rbind(fitness2p, O2)
  fitness2p$env[fitness2p$env == "O"] <- e
}

###
Plate3 <- fitness_cal(od_file="FitnessTurn3.xlsx",
                        strain_file="D_strains_A_T3.csv",
                        rep_file="D_replicate_A.csv",
                        medium_files="D_Medium_T3.csv",
                        blank_name="NO",
                        predict_model=OD_cell.spline_clean,
                        sample_name=NULL,
                        control="O",
                        spar_value=0.5)

fitness3 <- Plate3$fitness
fitness3$plate <- "plate3"
fitness3$env <- str_split(fitness3$Strain, "A|P", simplify=TRUE)[,1]

ggplot(data=fitness3, aes(x=Strain, y=RelativeFitness, col=Strain)) +
  geom_point() +
  theme_bw() +
  facet_wrap(~env, scale="free_x")
fitness3 <- subset(fitness3, Strain!="Congo" & Strain!="OAY" & env!="E1" & env!="E12")


O3 <- subset(fitness3, Strain=="O")
fitness3p <- subset(fitness3, Strain!="O")
for(e in unique(fitness3p$env)){
  fitness3p <- rbind(fitness3p, O3)
  fitness3p$env[fitness3p$env == "O"] <- e
}

###
#fitness4 <- fitness_cal(od_file="FitnessTurn4.xlsx",
#                        strain_file="D_strains_A_T4.csv",
#                        rep_file="D_replicate_A.csv",
#                        medium_files="D_Medium.csv",
#                        blank_name="NO",
#                        predict_model=OD_cell.spline_clean,
#                        sample_name=NULL,
#                        control="O",
#                        spar_value=0.5)
#fitness4$plate <- "plate4"
#fitness4$env <- str_split(fitness4$Strain, "A|P", simplify=TRUE)[,1]

#ggplot(data=fitness4, aes(x=Strain, y=RelativeFitness, col=Strain)) +
#  geom_point() +
#  theme_bw() +
#  facet_wrap(~env, scale="free_x")
#fitness4 <- subset(fitness4, env!="E13" & env!="E22")

#O4 <- subset(fitness4, Strain=="O")
#fitness4p <- subset(fitness4, Strain!="O")
#for(e in unique(fitness4p$env)){
#  fitness4p <- rbind(fitness4p, O4)
#  fitness4p$env[fitness4p$env == "O"] <- e
#}

###
#Plate5 <- fitness_cal(od_file="FitnessTurn5.xlsx",
#                        strain_file="D_strains_A_T5.csv",
#                        rep_file="D_replicate_A.csv",
#                        medium_files="D_Medium.csv",
#                        blank_name="NO",
#                        predict_model=OD_cell.spline_clean,
#                        sample_name=NULL,
#                        control="O",
#                        spar_value=0.5)

#fitness5 <- Plate5$fitness
#fitness5$plate <- "plate5"
#fitness5$env <- str_split(fitness5$Strain, "A|P", simplify=TRUE)[,1]

#fitness5 <- subset(fitness5, strain!="E7")

#ggplot(data=fitness5, aes(x=Strain, y=RelativeFitness, col=Strain)) +
#  geom_point() +
#  theme_bw() +
#  facet_wrap(~env, scale="free_x")



###
Plate6 <- fitness_cal(od_file="FitnessTurn6.xlsx",
                        strain_file="D_strains_A_T6.csv",
                        rep_file="D_replicate_A.csv",
                        medium_files="D_Medium.csv",
                        blank_name="NO",
                        predict_model=OD_cell.spline_clean,
                        sample_name=NULL,
                        control="O",
                        spar_value=0.5)

fitness6 <- Plate6$fitness
fitness6$plate <- "plate6"
fitness6$env <- str_split(fitness6$Strain, "A|P", simplify=TRUE)[,1]

ggplot(data=fitness6, aes(x=Strain, y=RelativeFitness, col=Strain)) +
  geom_point() +
  theme_bw() +
  facet_wrap(~env, scale="free_x")

fitness6 <- subset(fitness6, env!="E11")
fitness6 <- fitness6[-grep("a", fitness6$Strain),]

O6 <- subset(fitness6, Strain=="O")
fitness6p <- subset(fitness6, Strain!="O")
for(e in unique(fitness6p$env)){
  fitness6p <- rbind(fitness6p, O6)
  fitness6p$env[fitness6p$env == "O"] <- e
}


###
E1_Plate <- fitness_cal(od_file="FitnessTurn3.xlsx",
                          strain_file="D_strains_A_T3.csv",
                          rep_file="D_replicate_A.csv",
                          medium_files="D_Medium.csv",
                          blank_name="Congo",
                          predict_model=OD_cell.spline_clean,
                          sample_name="E1",
                          control="OAY",
                          control_blank="NOY",
                          spar_value=0.5)

E1_fitness <- E1_Plate$fitness
E1_fitness$plate <- "plate3"
E1_fitness$env <- "E1"
E1_fitness$Strain[E1_fitness$Strain=="OAY"] <- "O"

###
Plate7 <- fitness_cal(od_file="FitnessTurn7.xlsx",
                        strain_file="D_strains_A_T7.csv",
                        rep_file="D_replicate_A.csv",
                        medium_files="D_Medium.csv",
                        blank_name="NO",
                        predict_model=OD_cell.spline_clean,
                        sample_name=NULL,
                        control="O",
                        spar_value=0.5)

fitness7 <- Plate7$fitness
fitness7$plate <- "plate7"
fitness7$env <- str_split(fitness7$Strain, "A|P", simplify=TRUE)[,1]
fitness7 <- fitness7[-grep("t", fitness7$Strain), ]

O7 <- subset(fitness7, Strain=="O")
fitness7p <- subset(fitness7, Strain!="O")
for(e in unique(fitness7p$env)){
  fitness7p <- rbind(fitness7p, O7)
  fitness7p$env[fitness7p$env == "O"] <- e
}

ggplot(data=fitness7p, aes(x=Strain, y=RelativeFitness, col=Strain)) +
  geom_point() +
  theme_bw() +
  facet_wrap(~env, scale="free_x")


###
Plate8 <- fitness_cal(od_file="FitnessTurn8.xlsx",
                        strain_file="D_strains_A_T8.csv",
                        rep_file="D_replicate_A.csv",
                        medium_files="D_Medium.csv",
                        blank_name="NO",
                        predict_model=OD_cell.spline_clean,
                        sample_name=NULL,
                        control="O",
                        spar_value=0.5)

fitness8 <- Plate8$fitness
fitness8$plate <- "plate8"
fitness8$env <- str_split(fitness8$Strain, "A|P", simplify=TRUE)[,1]

O8 <- subset(fitness8, Strain=="O")
fitness8p <- subset(fitness8, Strain!="O")
for(e in unique(fitness8p$env)){
  fitness8p <- rbind(fitness8p, O8)
  fitness8p$env[fitness8p$env == "O"] <- e
}

ggplot(data=fitness8p, aes(x=Strain, y=RelativeFitness, col=Strain)) +
  geom_point() +
  theme_bw() +
  facet_wrap(~env, scale="free_x")


###
Plate9 <- fitness_cal(od_file="FitnessTurn9_2.xlsx",
                      strain_file="D_strains_A_T9_2.csv",
                      rep_file="D_replicate_9_2.csv",
                      medium_files="D_Medium.csv",
                      blank_name="NO",
                      predict_model=OD_cell.spline_clean,
                      sample_name=NULL,
                      control="O",
                      spar_value=0.5)

fitness9 <- Plate9$fitness
fitness9$plate <- "plate9"
fitness9 <- fitness9[fitness9$Strain %in% c("E7A5_5", "E7A10_5","E7A12_5","E7P_5","O"),]
fitness9$env <- str_split(fitness9$Strain, "A|P", simplify=TRUE)[,1]

O9 <- subset(fitness9, Strain=="O")
fitness9p <- subset(fitness9, Strain!="O")
for(e in unique(fitness9p$env)){
  fitness9p <- rbind(fitness9p, O9)
  fitness9p$env[fitness9p$env == "O"] <- e
}

ggplot(data=fitness9p, aes(x=Strain, y=RelativeFitness, col=Strain)) +
  geom_point() +
  theme_bw() +
  facet_wrap(~env, scale="free_x")

fitness9$Strain <- gsub("_5", "", fitness9$Strain)
fitness9p$Strain <- gsub("_5", "", fitness9p$Strain)

###
fitness_all <- rbind(fitness1, fitness2, fitness3, fitness6, fitness7, E1_fitness, fitness8, fitness9)

###plot fitness
fitness_all_p <- rbind(fitness1p, fitness2p, fitness3p, fitness6p, fitness7p, E1_fitness, fitness8p, fitness9p)
fitness_all_p$stat <- "A"
fitness_all_p$stat[grep("P", fitness_all_p$Strain)] <- "P"
fitness_all_p$stat[grep("O", fitness_all_p$Strain)] <- "O"
fitness_all_p$env <- factor(fitness_all_p$env, 
  levels=c("E1","E2","E3","E4","E5","E6","E7","E8","E9","E10","E11","E12","E13"))
fitness_all_p$stat <- factor(fitness_all_p$stat, levels=c("O","P","A"))

fitness_all_p$line <- as.character(fitness_all_p$stat)
for(e in unique(fitness_all_p$env)){
  fitness_all_p[fitness_all_p$env==e & fitness_all_p$stat=="A","line"] <- rep(c("A1","A2","A3"),each=5)
}
fitness_all_p$line <- factor(fitness_all_p$line, levels=c("O","P","A1","A2","A3"))

write.csv(fitness_all_p, file="250529_fitness_all.csv", quote=F, row.names=F)


svglite(file="260528_fitness_plot_1.svg", width=7, height=9)
ggplot(data=fitness_all_p, aes(x=Strain, y=RelativeFitness, color=line, shape=stat)) +
  geom_point() +
  scale_color_manual(values=c("O"="#33A02C", "P"="#E31A1C", 
                    "A1"="#225EA8","A2"="#225EA8","A3"="#225EA8")) +
  xlab("") + ylab("Relative Fitness") +
  theme_bw() +
  theme(legend.position="none",
        axis.text=element_text(size=12),
        axis.text.x=element_text(angle=45, hjust=1, vjust=1),
        axis.title=element_text(size=14),
        panel.grid.minor=element_blank()) + 
  facet_wrap(~env, scale="free_x") 
dev.off()

svglite(file="260528_fitness_plot_2.svg", width=10, height=4)
ggplot(data=fitness_all_p, aes(x=env, y=RelativeFitness, color=line, shape=stat)) +
  geom_hline(yintercept=1, linetype="dashed") +
  geom_point(position=position_dodge(width=0.6), size=2.5, alpha=0.7) +
  scale_color_manual(values=c("O"="#33A02C", "P"="#E31A1C", 
                    "A1"="#225EA8","A2"="#225EA8","A3"="#225EA8")) +
  xlab("Environments") + ylab("Relative fitness") + ylim(0.6, 1.2) +
  theme_classic() +
  theme(legend.position="none",
        axis.text=element_text(size=16),
        axis.title=element_text(size=18))
dev.off()

###
# plot mean and sd
table(fitness_all_p$Strain)

#fitness_all_p$env[which(fitness_all_p$stat == "O")] <- "SC"

fitness_all_sum <- fitness_all_p %>% group_by(Strain, env) %>%
  summarise(RelativeFitness_mean=mean(RelativeFitness),
            RelativeFitness_sd=sd(RelativeFitness),
            RelativeFitness_se=sd(RelativeFitness)/sqrt(length(RelativeFitness)),
            stat=unique(stat),
            line=unique(line))


fitness_all_sum <- arrange(fitness_all_sum, RelativeFitness_mean, env)
fitness_all_sum$env <- factor(fitness_all_sum$env, unique(fitness_all_sum$env))

svglite(file="260528_fitness_mean_plot_3.svg", width=10, height=4)
ggplot(data=fitness_all_sum, aes(x=env, y=RelativeFitness_mean, color=line, shape=stat)) +
  geom_hline(yintercept=1, linetype="dashed") +
  geom_errorbar(position=position_dodge(width=0.6),
                aes(ymin=RelativeFitness_mean-RelativeFitness_se,
                    ymax=RelativeFitness_mean+RelativeFitness_se), width=0.6) +
  geom_point(position=position_dodge(width=0.6), size=2.5) +
  scale_color_manual(values=c("O"="#33A02C", "P"="#E31A1C", 
                    "A1"="#225EA8","A2"="#225EA8","A3"="#225EA8")) +
  xlab("Environments") + ylab("Relative fitness") + 
  ylim(0.7, 1.1) +
  theme_classic() +
  theme(legend.position="none",
        axis.text=element_text(size=16), 
        axis.title=element_text(size=16),
        legend.text=element_text(size=16),
        axis.text.x = element_text(margin = margin(t = 5)),
        axis.title.x = element_text(margin = margin(t = 8)),
        axis.text.y = element_text(margin = margin(r = 5)),
        axis.title.y = element_text(margin = margin(r = 8)))
dev.off()


display.brewer.pal(9,"Set1")
brewer.pal(9,"Set1")

"O"="#33A02C", "P"="#E31A1C", "A"="#225EA8"

#####################################################
###plot OD and Cell number for sampling

growth1 <- Plate1$growth[-grep("E2A|E2P", Plate1$growth$strain), ]
growth2 <- Plate2$growth[-grep("E7|E8|O", Plate2$growth$strain), ]
growth3 <- Plate3$growth[-grep("Congo|O|OAY|E1A|E1P|E12", Plate3$growth$strain), ]
growth6 <- Plate6$growth[-grep("O|E11|a", Plate6$growth$strain), ]
growth7 <- Plate7$growth[-grep("O|t", Plate7$growth$strain), ]
growth8 <- Plate8$growth[-grep("O", Plate8$growth$strain), ]
growth9 <- Plate9$growth[Plate9$growth$strain %in% c("E7A5_5", "E7A10_5","E7A12_5","E7P_5"), ]

growth_E1 <- subset(E1_Plate$growth, strain!="OAY")

growth_df <- do.call(rbind, list(growth1,growth2,growth3,growth6,growth7,growth8,growth9,growth_E1))
growth_df$Env <- str_split(growth_df$strain, "A|P", simplify=TRUE)[,1]

growth_df$stat <- "A"
growth_df$stat[grep("P", growth_df$strain)] <- "P"
growth_df$stat[grep("O", growth_df$strain)] <- "O"

growth_df$Env <- factor(growth_df$Env, 
  levels=c(c("E1","E2","E3","E4","E5","E6","E7","E8","E9","E10","E11","E12","E13","O")),
  labels=c("E1: Congo red", "E2: Neomycin", "E3: 5-Fluorocytosine", "E4: Diphenhydramine\nhydrochloride", 
           "E5: CoCl2","E6: NiCl2","E7: Climbazole","E8: Mycophenolic\nacid","E9: SMI481",
           "E10: Cycloheximide","E11: Trifluoperazine","E12: Clotrimazole","E13: Voriconazole","SC"))


###
growth_curve_p <- ggplot(growth_df, aes(x=time, y=cell_number, color=stat, shape=strain)) +
  geom_line(linewidth=1.1) +
  scale_color_manual(values=c("O"="#33A02C", "P"="#E31A1C", "A"="#225EA8")) +
  ylab(expression("Cell number  " ~ "(" * "\u00D7" * 10^7 * ")")) + xlab("Time (h)") +
  scale_x_continuous(breaks=c(0,8,16,24), labels=c(0,8,16,24), limits=c(0,24)) +
  geom_hline(yintercept=c(0.8,2), linetype="dashed", color="black") +
  annotate("rect", ymin=0.8, ymax=2, xmin=-Inf, xmax=Inf, alpha=0.2, fill="gray30") +
  theme_bw() +
  theme(legend.position="none", panel.grid.minor=element_blank(),
        strip.text = element_text(size=12),
        strip.background = element_rect(fill="grey96", color=NA),
        axis.text=element_text(size=16), 
        axis.title=element_text(size=16),
        legend.text=element_text(size=16),
        axis.text.x = element_text(margin = margin(t = 5)),
        axis.title.x = element_text(margin = margin(t = 8)),
        axis.text.y = element_text(margin = margin(r = 5)),
        axis.title.y = element_text(margin = margin(r = 8)),
        plot.margin = margin(5, 15, 5, 5)) +
  facet_wrap(~Env)

svglite(file="260525_growth_curve_sampling_cell_number.svg", height=8, width=8)
growth_curve_p
dev.off()

###

growth_df$sample <- "f"
#growth_df[which(growth_df$Env=="E14 Climbazole" & growth_df$stat=="A" & growth_df$cell_number < 0.5 ), "growth_rate"] <- NA


growth_df$sample[which(growth_df$cell_number > 0.8 & growth_df$cell_number < 2)] <- "t"

growth_df_s <- subset(growth_df, sample=="t")
growth_df_time <- growth_df_s %>% group_by(strain) %>% 
  summarise(Env=unique(Env), time_min=min(time), time_max=max(time), stat=unique(stat))
growth_df_time$stat <- factor(growth_df_time$stat, levels=c("P","A","O"))


growth_rate_p <- ggplot(growth_df, aes(x=time, y=growth_rate, color=stat, shape=strain)) +
  geom_line(linewidth=1.1) +
  #ylab("Growth rate (cell number/h)") + xlab("Time (h)") +
  ylab(expression("Growth rate " ~ ("h"^-1))) + xlab("Time (h)") +
  scale_x_continuous(breaks=c(0,8,16,24), labels=c(0,8,16,24), limits=c(0,24)) +
  #geom_hline(yintercept=c(0.8,2), linetype="dashed", color="black") +
  geom_rect(data=growth_df_time, aes(xmin=time_min, xmax=time_max, 
            ymin=-Inf, ymax=Inf, fill=stat), alpha=0.2, inherit.aes = FALSE) +
  scale_color_manual(values=c("O"="#33A02C", "P"="#E31A1C", "A"="#225EA8")) +
  scale_fill_manual(values=c("O"="#33A02C", "P"="#E31A1C", "A"="#225EA8")) +
  theme_bw() +
  theme(legend.position="none", panel.grid.minor=element_blank(),
        strip.text = element_text(size=12),
        strip.background = element_rect(fill="grey96", color=NA),
        axis.text=element_text(size=16), 
        axis.title=element_text(size=16),
        legend.text=element_text(size=16),
        axis.text.x = element_text(margin = margin(t = 5)),
        axis.title.x = element_text(margin = margin(t = 8)),
        axis.text.y = element_text(margin = margin(r = 5)),
        axis.title.y = element_text(margin = margin(r = 8)),
        plot.margin = margin(5, 5, 5, 15)) +
  facet_wrap(~Env)

svglite(file="260525_growth_rate.svg", height=8, width=8)
growth_rate_p
dev.off()


#########################################################
###plot the cell number of actual sampling
FinalExper <- read.xlsx(file = "Sampling_cell_number.xlsx", sheetName = "Cal")

#medians <- tapply(FinalExper$CellNumber, FinalExper$Type, median)
#sorted_groups <- names(sort(medians))   # 中位数从小到大对应的组名
#FinalExper$Type <- factor(FinalExper$Type, levels = sorted_groups)

FinalExper$Env <- str_split(FinalExper$Type, "A|P", simplify=TRUE)[,1]

FinalExper$Env <- factor(FinalExper$Env,
  levels=c("O","E1","E2","E3","E4","E5","E6","E7","E8","E9","E10","E11","E12","E13"))

FinalExper$stat <- "A"
FinalExper$stat[grep("P", FinalExper$Type)] <- "P"
FinalExper$stat[grep("O", FinalExper$Type)] <- "O"

for(e in unique(FinalExper$Env)){
  if(e=="O"){next}
  type <- unique(FinalExper$Type[which(FinalExper$Env==e & FinalExper$stat!="P")])
  for(i in 1:length(type)){
    FinalExper$stat[which(FinalExper$Type == type[i])] <- paste("A",i,sep="")
  }
}

FinalExper$stat <- factor(FinalExper$stat, levels=c("O","P","A1","A2","A3"))    

display.brewer.all()
display.brewer.pal(9,"YlOrRd")
brewer.pal(9,"YlOrRd")
display.brewer.pal(9,"YlGnBu")
brewer.pal(9,"YlGnBu")
display.brewer.pal(9,"YlGn")
brewer.pal(9,"Paired")

sample_p <- ggplot(data=FinalExper, aes(x=Env, y=CellNumber, color=stat)) +
  geom_boxplot(width=0.8, position = position_dodge2(width = 0.75, preserve = "single")) +
  labs(x=("Environments"), y=expression("Cell number " ~ "(" * "\u00D7" * 10^7 * ~"cells/mL" * ")")) +
  geom_jitter(position = position_jitterdodge(jitter.width = 0.15,dodge.width = 0.75),
              size = 1.5) + 
  geom_hline(yintercept=c(0.8,2), linetype="dashed", linewidth=0.8) +
  ylim(c(0,2.5)) +
  scale_color_manual(values=c("O"="#33A02C", "P"="#E31A1C", 
                      "A1"="#225EA8","A2"="#225EA8","A3"="#225EA8"),
                     breaks = c("O", "P", "A1"), labels = c("O","P","A"),
                     name = "Population Type", guide = guide_legend(nrow = 1)) +
  theme_classic() +
  theme(legend.position=c(0.5,0.9),
        legend.title=element_blank(),
        axis.text=element_text(size=16), 
        axis.title=element_text(size=16),
        legend.text=element_text(size=16),
        axis.text.x = element_text(margin = margin(t = 5)),
        axis.title.x = element_text(margin = margin(t = 8)),
        axis.text.y = element_text(margin = margin(r = 5)),
        axis.title.y = element_text(margin = margin(r = 8)))

svglite(file="260524_sample_cell_number.svg", width=12, height=4)
sample_p
dev.off()


#
svglite(file="261102_sample_stage_plot.svg", width=15, height=12)
(growth_curve_p | growth_rate_p)/sample_p +  plot_layout(heights = c(1.5, 1))
dev.off()





################################


# 保留时间
rt <- seq(0, 20, by = 0.01)

# 随机生成多个峰
n_peaks <- 20

peak_pos <- runif(n_peaks, 1, 19)      # 峰位置
peak_height <- runif(n_peaks, 500, 5000)
peak_width <- runif(n_peaks, 0.03, 0.25)

# TIC信号
tic <- rep(0, length(rt))

for(i in 1:n_peaks){
  tic <- tic +
    peak_height[i] *
    exp(-(rt - peak_pos[i])^2 / (2 * peak_width[i]^2))
}

# 添加基线和噪音
baseline <- 100 + 20*sin(rt/2)
noise <- rnorm(length(rt), 0, 50)

tic <- tic + baseline + noise
tic[tic < 0] <- 0

dat <- data.frame(
  RT = rt,
  Intensity = tic
)


svglite(file="260610_chromatogram_plot-4.svg", height=2, width=2.5)
ggplot(dat, aes(RT, Intensity)) +
  geom_line(linewidth = 0.4) +
  theme_bw(base_size = 10) +
  labs(
    x = "Retention Time (min)",
    y = "Intensity"
  ) +
  theme(
    plot.title = element_text(hjust = 0.5),
    axis.text=element_blank(),
    panel.grid=element_blank()
  )
dev.off()

##########################
###growth curve

E1_gc <- SMO_Cali_DT
E1A4 <- rowMeans(E1_gc[,1:5])
E1A7 <- rowMeans(E1_gc[,6:10])
E1A10 <- rowMeans(E1_gc[,11:15])
E1P <- rowMeans(E1_gc[,16:20])
O <- rowMeans(E1_gc[,21:22])

E1_gc_mean <- data.frame(Time=Data$Time, E1A4=E1A4, E1A7=E1A7, E1A10=E1A10, E1P=E1P, O=O)


E1_gc_long <- pivot_longer(E1_gc_mean, 2:6, names_to="strain", values_to="cell_number")
E1_gc_long$stat <- "A"
E1_gc_long$stat[grep("P", E1_gc_long$strain)] <- "P"
E1_gc_long$stat[grep("O", E1_gc_long$strain)] <- "O"
#E1_gc_long$stat <- factor(E1_gc_long$stat, c("O", "P", "A"))

svglite(file="260610_growth_curve_plot_E1.svg", width=2.5, height=2.5)
ggplot(E1_gc_long, aes(x=Time, y=cell_number, color=stat, shape=strain)) +
  geom_line(linewidth=1.2) +
  scale_color_manual(values=c("O"="#33A02C", "P"="#E31A1C", "A"="#225EA8"), 
                     limits=c("O", "P", "A")) +
  labs(x="Time (h)", y="Cell number", color=NULL) +
  scale_x_continuous(breaks=c(0,8,16,24), labels=c(0,8,16,24), limits=c(0,24)) +
  geom_hline(yintercept=c(0.8,2), linetype="dashed", color="black") +
  annotate("rect", ymin=0.8, ymax=2, xmin=-Inf, xmax=Inf, alpha=0.2, fill="gray30") +
  theme_bw() +
  theme(legend.position=c(0.2,0.75), panel.grid=element_blank(),
        axis.text=element_blank())
dev.off()















