
library(dplyr)
library(reshape2)
library(RColorBrewer)
library(ggplot2)
library(ggsci)
library("scales")
library(reshape2)
library(ggplot2)



lvl=data[order(data$hypo+data$hyper,decreasing = T),c("encrypt_ID")]
summary(data$hypo+data$hyper)
summary(data$total)
summary(data$fusion_num)
##############
#epimutation
###############

epimutation=data[,c("encrypt_ID","emb", "hypom", "hyperm")]
epimutation$encrypt_ID=factor(epimutation$encrypt_ID,levels = lvl)

df1=melt(epimutation,id.vars = c("encrypt_ID"),
         measure.vars=list("hypom", "hyperm"),
         variable.name="Epimutation",
         value.name = "count")
df1$encrypt_ID=factor(df1$encrypt_ID,levels = lvl)
df1$Epimutation=factor(df1$Epimutation,levels=c("hypom", "hyperm"),
                       labels=c("hypomethylation", "hypermethylation"))
# df1$count=log10(df1$count)
df1$lbl=ifelse(is.na(df1$count),"*",NA)
labels=c(eval(bquote(expression(5%*%10^.(6)))),
         eval(bquote(expression(1%*%10^.(7)))),
         eval(bquote(expression(1.5%*%10^.(7)))))
bar1=ggplot(df1,aes(x=encrypt_ID,y=count,fill=Epimutation))+
  geom_bar(stat='identity')+
  theme_bar()+
  labs(y='Epimutation')+
  geom_text(aes(label = lbl,y=0))+
  scale_y_continuous(expand=c(0,0),breaks = c(0,5e6, 1e7, 1.5e7),
                     labels = c(0,eval(bquote(expression(5%*%10^.(6)))),
                                eval(bquote(expression(1%*%10^.(7)))),
                                eval(bquote(expression(1.5%*%10^.(7))))))+
  scale_fill_manual(values=c("#3C5488FF","#DC0000FF"),name='Epimutation')
# +
#   theme(legend.position  = c(1, 1),legend.justification = c(1,1))
bar1

##########
#HMR
hmr_df_t=data
# lvl <- hmr_df_t[order(hmr_df_t$total,hmr_df_t$histology,decreasing = T),"encrypt_ID"]
hmr_df_t$encrypt_ID <- factor(hmr_df_t$encrypt_ID,levels=lvl)
colnames(hmr_df_t)
df2=melt(hmr_df_t,id.vars = c("WGBS_ID","encrypt_ID","group"),
         measure.vars=list("Intergenic"    ,                "intron"  ,                     
                           "exon"       ,                   "UTR3"   ,                       "UTR5"  ,                       
                           "Enhancer"         ,             "Promoter" ),
         variable.name="FGD",
         value.name = "count")
df2$FGD <- factor(df2$FGD,
                  levels=c("Promoter","Enhancer", "UTR5","UTR3", 
                           "exon","intron", "Intergenic"),
                  labels = c("Promoter","Enhancer", "5'UTR","3'UTR", 
                             "Exon","Intron",                     
                             "Intergenic"))
df2$lbl=ifelse(is.na(df2$count),"*",NA)

bar2=ggplot(df2,aes(x=encrypt_ID,y=count,fill=FGD))+
  geom_bar(stat='identity')+
  theme_bar()+
  labs(y='HMR count in FGD')+
  scale_y_continuous(expand=c(0,0),breaks = c(0,25000, 50000, 75000),
                     labels = c(0,eval(bquote(expression(2.5%*%10^.(4)))),
                                eval(bquote(expression(5%*%10^.(4)))),
                                eval(bquote(expression(7.5%*%10^.(4))))))+
  # scale_y_continuous(labels = scales::percent)+
  scale_fill_manual(values=pal_npg("nrc")(10)[1:7],name="FGD")
# +
#   theme(legend.position = c(1, 1),legend.justification = c(1,1))
bar2



#CPG
df3=melt(hmr_df_t,id.vars = c("WGBS_ID","encrypt_ID","group"),
         measure.vars=list("CpG_shelf", "CpG_shore", "CpG_island"),
         variable.name="CpG_content",
         value.name = "count")
df3$CpG_content <- factor(df3$CpG_content,
                          levels=c("Open_sea", "CpG_shelf", "CpG_shore", "CpG_island"),
                          labels = c( "Open sea", "CpG shelf", "CpG shore", "CpG island"))
df3$lbl=ifelse(is.na(df3$count),"*",NA)

bar3=ggplot(df3,aes(x=encrypt_ID,y=count,fill=CpG_content))+
  geom_bar(stat='identity')+
  theme_bar()+ 
  labs(y='HMR count in CpG content')+
  scale_y_continuous(expand=c(0,0),breaks = c(0,5000,10000, 15000, 20000,25000),
                     labels = c(0,eval(bquote(expression(5%*%10^.(3)))),
                                eval(bquote(expression(1%*%10^.(4)))),
                                eval(bquote(expression(1.5%*%10^.(4)))),
                                eval(bquote(expression(2%*%10^.(4)))),
                                eval(bquote(expression(2.5%*%10^.(4))))))+
  # scale_y_continuous(labels = scales::percent)+
  scale_fill_manual(values=c( "#B39D8F","#AF2A0D","#0072B2"),name="CpG content")
# +
#   theme(legend.position  = c(1, 1),legend.justification = c(1,1))
bar3


#FUSION
df4=melt(data,id.vars = c("encrypt_ID"),
         measure.vars=list("fusion_num"),
         variable.name="fusion",
         value.name = "count")

df4<-within(df4,{
  lbl=ifelse(is.na(count),"*",NA)
})

bar4=ggplot(df4,aes(x=encrypt_ID,y=count))+
  geom_bar(stat='identity')+
  theme_bar()+ 
  labs(y='Fusion')+
  scale_y_continuous(expand = c(0, 0))+geom_text(aes(label = lbl,y=0))
# scale_y_continuous(labels = scales::percent)+
bar4


#CNV
df5=melt(data,id.vars = c("encrypt_ID"),
         measure.vars=list("Gain","Loss"),
         variable.name="cnv",
         value.name = "count")
df5$count=df5$count/10
df5<-within(df5,{
  lbl=ifelse(is.na(count),"*",NA)
})

bar5=ggplot(df5,aes(x=encrypt_ID,y=count,fill=cnv))+
  geom_bar(stat='identity')+
  theme_bar()+ 
  labs(y='CNA')+
  scale_y_continuous(expand = c(0, 0),
                     breaks = c(0,500, 1000, 1500,2000,2500),
                     labels = c(0,500,paste0(1,",000"),paste0(1,",500"),paste0(2,",000"),
                                paste0(2,",500")
                     ))+geom_text(aes(label = lbl,y=0))+
  scale_fill_manual(values=c("#3B4992FF","#EE0000FF"),name="CNA")
# +
#   theme(legend.position  = c(1, 1),legend.justification = c(1,1))
# scale_y_continuous(labels = scales::percent)+
bar5

#TMB
df6=melt(data,id.vars = c("encrypt_ID"),
         measure.vars=list("total_perMB"),
         variable.name="TMB",
         value.name = "count")

df6<-within(df6,{
  lbl=ifelse(is.na(count),"*",NA)
})

bar6=ggplot(df6,aes(x=encrypt_ID,y=count))+
  geom_bar(stat='identity',colour ="#3C5488FF" )+
  theme_bar()+ 
  labs(y='TMB')+
  scale_y_continuous(expand = c(0, 0))+geom_text(aes(label = lbl,y=0))

# scale_y_continuous(labels = scales::percent)+
bar6



##########################
##annotation
df_tile=data
df_tile$ratio=df_tile$CpG_island/df_tile$total

library(aplot)
library(tidyverse)
library(scales)
colors3 <- brewer.pal(n=10, name='Set1')




df_tile$group="Histology"
df_tile$histology=factor(df_tile$histology,levels =c("LUAD" ,"LUSC","Others" ) )
group3 <- 
  ggplot(df_tile,aes(x=encrypt_ID,group,fill=histology))+
  geom_tile()+
  scale_y_discrete(expand = c(0,0),position="left")+
  scale_x_discrete(expand=c(0,0)) +
  scale_fill_manual(values=c("#E64B35FF", "#4DBBD5FF", "#00A087FF"),name="Histology")+
  theme_void()+
  theme_niwot()
df_tile$group="Sex"
group2 <- 
  ggplot(df_tile,aes(x=encrypt_ID,group,fill=as.factor(gender)))+
  geom_tile()+
  scale_y_discrete(expand = c(0,0),position="left")+
  scale_x_discrete(expand=c(0,0)) +
  scale_fill_manual(values= c( "#CC79A7","#0072B2"),,name="Gender")+
  theme_void()+
  theme_niwot()
df_tile$group="Age"
df_tile$age_group=ifelse(df_tile$age<65,"<65",">=65")
group1 <- 
  ggplot(df_tile,aes(x=encrypt_ID,group,fill=age_group))+
  geom_tile()+
  scale_y_discrete(expand = c(0,0),position="left")+
  scale_x_discrete(expand=c(0,0)) +
  scale_fill_manual(values= c( "#F39B7FFF", "#8491B4FF"),name="Age")+
  theme_void()+
  theme_niwot()

df_tile$group="Stage"
df_tile$stage_8th_s[is.na(df_tile$stage_8th_s)]<-"ND"
group4 <- 
  ggplot(df_tile,aes(x=encrypt_ID,group,fill=stage_8th_s))+
  geom_tile()+
  scale_y_discrete(expand = c(0,0),position="left")+
  scale_x_discrete(expand=c(0,0)) +
  scale_fill_manual(values= c( "#8F7700FF", "#3B3B3BFF", "#A73030FF","#4A6990FF","grey"),name="Age")+
  theme_void()+
  theme_niwot()


library("grid")
library("ggplotify")
library(cowplot)
library(ggpubr)
group=ggarrange(group1,group2,group3,ncol=1,align = "v")
f=plot_grid(group1,group2,group3,group4,bar1,bar2,bar3,bar4,bar5,bar6,ncol=1,align = "v",
            rel_heights = c(rep(1.1,4),rep(10,6)))


