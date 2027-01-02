suppressPackageStartupMessages({library(ggplot2);library(patchwork)})
args <- commandArgs(TRUE)
if (length(args) < 3) stop("Supply the clinical screen, assembled table and panel output directories.")
screens <- args[1]
tables <- args[2]
dest <- args[3]
dir.create(dest, showWarnings = FALSE, recursive = TRUE)
args <- args[-(1:3)]


a <- read.csv(file.path(tables, "clinical.csv"), stringsAsFactors = FALSE)
top <- read.csv(file.path(tables, "tier1.csv"), stringsAsFactors = FALSE)
a <- transform(a, panel = ifelse(trait == "eGFR_Slope", "slope", ifelse(trait == "Kidney", "event", trait)),
               omic = omic_type, effect = beta, tier1 = as.logical(tier1))
columns <- c("panel", "omic", "feature", "effect", "p", "q", "tier1")
# Keep the standard errors with their corresponding T2DM estimates.
t2dm <- a[a$panel == "T2DM", c(columns, "se")]
a <- a[columns]
for (trait in c("egfr", "uacr")) {
    for (panel in c("olink", "nmr")) {
        x <- read.csv(file.path(screens, paste0(trait, "_", panel, ".csv")), stringsAsFactors = FALSE)
        layer <- if (panel == "olink") "proteomics" else "metabolomics"
        if (panel == "olink") x$feature <- toupper(x$feature)
        genes <- top$feature[top$omic_type == layer & top$trait == "eGFR"]
        x$panel <- trait
        x$omic <- layer
        x$effect <- x$beta
        x$tier1 <- x$feature %in% genes & x$q < .05
        a <- rbind(a, x[columns])
    }
}
stopifnot(!anyNA(a), all(is.finite(a$effect)))
# Label coordinates for the final panel layout.
positions <- read.csv(text='trait,label,xx,yy
LDL,INHBC,0.7275103988560235,0.8170348840108682
LDL,THOP1,0.4936499945226545,0.873945616305416
LDL,ANGPTL3,0.768295943354822,0.6245870379376932
LDL,SDHB,0.5078513113493601,0.680967882951124
LDL,CTF1,0.500259661822178,0.481340911774942
LDL,MPI,0.920041152951416,0.43213775973663704
LDL,COMT,0.6949152477576829,0.288664493413164
LDL,EGF,0.314777077653737,0.6735350553997361
LDL,IL1RN,0.8842281879194631,0.3364369956548727
LDL,PRSS53,0.21623395848219193,0.4804558670051022
LDL,PKN3,0.10570469798657718,0.10055865921787703
LDL,CTSB,0.451795416889623,0.288660374838997
LDL,NCAN,0.8271812080536913,0.09435133457479819
LDL,CD300LG,0.3104026845637584,0.10055865921787703
LDL,INHBB,0.6124161073825504,0.09435133457479819
LDL,Clinical_LDL_C,0.7734899328859061,0.7656826568265683
LDL,LDL_size,0.23993288590604026,0.6672816728167282
LDL,HDL_size,0.21644295302013422,0.21832718327183273
LDL,Phosphoglyc,0.709731543624161,0.24907749077490776
LDL,Cholines,0.6728187919463087,0.44587945879458796
T2DM,CTSB,0.243422595498149,0.40271644434284
T2DM,TSPAN8,0.867085810744767,0.288568641914931
T2DM,RALY,0.6828859060402684,0.11918063314711352
T2DM,PAM,0.646821258235108,0.402704322884457
T2DM,NOTCH2,0.435635043565319,0.210197362655842
T2DM,VLDL_size,0.8271812080536913,0.2736777367773678
T2DM,Unsaturation,0.19630872483221476,0.2859778597785978
T2DM,MUFA,0.5016778523489933,0.525830258302583
T2DM,Glucose,0.21308724832214765,0.7964329643296433
T2DM,GlycA,0.8271812080536913,0.7964329643296433
CAD,PCSK9,0.5553691275167785,0.47655748233782913
CAD,FN1,0.6761744966442953,0.2774566473988439
CAD,NUDT5,0.39429530201342283,0.15642458100558654
CAD,L_HDL_P,0.2231543624161074,0.8148831488314884
CAD,HDL_size,0.7969798657718121,0.6980319803198032
CAD,L_HDL_CE,0.21308724832214765,0.5381303813038131
CAD,L_HDL_PL,0.17953020134228187,0.24292742927429276
CAD,M_LDL_TG,0.8171140939597316,0.3843788437884379
SBP,FGR,0.7265100671140939,0.36126629422718803
SBP,CFHR5,0.7667785234899329,0.11918063314711352
SBP,OGN,0.41442953020134227,0.13615928066795113
SBP,Phe,0.16946308724832215,0.7226322263222632
SBP,VLDL_size,0.7701342281879194,0.7164821648216483
SBP,HDL_size,0.23657718120805368,0.43357933579335795
SBP,XXL_VLDL_P,0.7667785234899329,0.3966789667896679
SBP,Creatinine,0.6258389261744967,0.1937269372693727
DBP,NCAN,0.4815436241610738,0.32883750802825945
DBP,CES2,0.7667785234899329,0.6242774566473989
DBP,Clinical_LDL_C,0.24664429530201343,0.7595325953259533
DBP,Cholines,0.8271812080536913,0.531980319803198
DBP,HDL_size,0.20302013422818793,0.507380073800738
DBP,LDL_size,0.2936241610738255,0.24292742927429276
DBP,Phosphoglyc,0.8104026845637584,0.25522755227552274
BMI,VGF,0.2600671140939597,0.8554913294797688
BMI,CSF3,0.5855704697986577,0.8490687219010918
BMI,SHISA5,0.8708053691275168,0.8490687219010918
BMI,DCXR,0.6493288590604027,0.6435452793834296
BMI,FLT3,0.3640939597315436,0.47013487475915217
BMI,HYOU1,0.5889261744966443,0.46371226718047526
BMI,CPA2,0.10906040268456375,0.25818882466281307
BMI,ARG1,0.30033557046979864,0.26461143224149
BMI,DUSP13,0.535234899328859,0.24534360950545916
BMI,CACYBP,0.8473154362416108,0.25818882466281307
BMI,UROD,0.7734899328859061,0.10055865921787703
BMI,NCR3LG1,0.25,0.10055865921787703
BMI,HDL_size,0.20973154362416108,0.7841328413284133
BMI,VLDL_size,0.7936241610738255,0.7779827798277983
BMI,Phe,0.7332214765100671,0.507380073800738
BMI,XXL_VLDL_PL,0.25,0.476629766297663
BMI,XXL_VLDL_P,0.5956375838926175,0.1937269372693727
TG,SERPINF2,0.16275167785234898,0.9068721901091843
TG,CRELD2,0.44798657718120805,0.9068721901091843
TG,GSTA3,0.6828859060402684,0.8490687219010918
TG,LCAT,0.8942953020134228,0.8490687219010918
TG,CD300LG,0.14261744966442952,0.7013487475915221
TG,SDHB,0.5218120805369127,0.6563904945407836
TG,IL1RN,0.8942953020134228,0.6435452793834296
TG,MEGF9,0.3070469798657718,0.5407835581245986
TG,NCAN,0.10906040268456375,0.40590879897238274
TG,AKR1C4,0.47818791946308725,0.4315992292870905
TG,SV2A,0.7265100671140939,0.4187540141297366
TG,SF3B4,0.2701342281879195,0.22607578676942833
TG,ANGPTL3,0.8305369127516778,0.2196531791907514
TG,IGHMBP2,0.2902684563758389,0.10055865921787703
TG,CD14,0.6895973154362416,0.10055865921787703
TG,Clinical_LDL_C,0.25,0.7902829028290284
TG,VLDL_size,0.7969798657718121,0.7164821648216483
TG,LDL_size,0.2197986577181208,0.470479704797048
TG,HDL_size,0.19966442953020133,0.24292742927429276
TG,Phosphoglyc,0.7835570469798657,0.24292742927429276
HDL,SDC1,0.26677852348993286,0.8490687219010918
HDL,PON1,0.4748322147651007,0.9068721901091843
HDL,CD300LG,0.8473154362416108,0.8490687219010918
HDL,TNFSF13B,0.16275167785234898,0.6563904945407836
HDL,ANGPTL3,0.7332214765100671,0.714193962748876
HDL,GRN,0.4848993288590604,0.5600513808606293
HDL,LCAT,0.2936241610738255,0.4572896596017983
HDL,AKR1C4,0.4983221476510067,0.25818882466281307
HDL,HDGF,0.7768456375838926,0.25818882466281307
HDL,MEP1B,0.24664429530201343,0.10055865921787703
HDL,GALNT2,0.6661073825503355,0.10055865921787703
HDL,Clinical_LDL_C,0.2533557046979866,0.7472324723247232
HDL,Phosphoglyc,0.7667785234899329,0.7841328413284133
HDL,HDL_size,0.7802013422818792,0.531980319803198
HDL,VLDL_size,0.24664429530201343,0.3044280442804428
HDL,LDL_size,0.7197986577181208,0.24907749077490776',stringsAsFactors=FALSE)
stopifnot(nrow(a)==12*(2919+325), !anyDuplicated(a[c("panel","omic","feature")]))
# Colors, labels, typography, dashed line and panel dimensions match the source.
TIER1_COLOR <- "#E31A1C"
GOLD_COLOR <- "#FFB300"
GRAY <- "#A0A0A0"
GRAY_PROT <- "#CDCDCD"
FONT_AXIS_TITLE <- 20
FONT_AXIS_TEXT <- 18
FONT_GENE_LABEL <- 5.6
FONT_META_LABEL <- 6.0
FONT_DIR_LABEL <- 5.5
FONT_PANEL_TITLE <- 22
# Gold marks selected Tier 1 proteins with q < 0.05.
HIGH_CONF_PROTEINS <- list(egfr=c("PGF","INHBC"),uacr=c("CTSB","INHBC"),
                           slope=c("PGF","INHBC"),event=c("CTSB","INHBC"),CAD="PCSK9",T2DM=c("TSPAN8","PAM"))
labels <- c(egfr="Baseline eGFR",uacr="UACR",slope="eGFR Slope",event="Kidney Event",CAD="Coronary Artery Disease",T2DM="Type 2 Diabetes")
files <- c(egfr="Fig2A_Baseline_eGFR",uacr="Fig2B_UACR",slope="Fig3A_eGFR_Slope",event="Fig3B_Kidney_Event",CAD="Fig3C_Coronary_Artery_Disease",T2DM="Fig3D_Type_2_Diabetes")

extra <- c("SBP","DBP","LDL","HDL","TG","BMI")
HIGH_CONF_PROTEINS <- c(HIGH_CONF_PROTEINS,list(SBP="OGN", DBP="NCAN", LDL=c("ANGPTL3","INHBC"),
 HDL=c("LCAT","GALNT2"), TG=c("ANGPTL3","PLTP"), BMI="VGF"))
labels <- c(labels,SBP="Systolic BP",DBP="Diastolic BP",LDL="LDL Cholesterol",
 HDL="HDL Cholesterol",TG="Triglycerides",BMI="Body Mass Index")
files <- c(files,SBP="Fig2C_SBP",DBP="Fig2D_DBP",LDL="Fig2E_LDL_Cholesterol",
 HDL="Fig2F_HDL_Cholesterol",TG="Fig2G_Triglycerides",BMI="Fig2H_BMI")
load_panel <- function(k,m){
 d <- if(k=="T2DM") t2dm[t2dm$omic==m,] else a[a$panel==k & a$omic==m,]
 stopifnot(nrow(d)==if(m=="proteomics")2919 else 325,
           max(abs(p.adjust(d$p,"BH")-d$q))<1e-9,all(d$q[d$tier1]<.05))
 d$highlight <- ifelse(d$tier1,"Tier 1","Other")
 if(m=="proteomics"){
   d$highlight[d$feature %in% HIGH_CONF_PROTEINS[[k]] & d$tier1]<-"Gold"
 }
 if(k=="T2DM"){
   # Evaluate two-sided Wald tails in log space, including very small P values.
   stopifnot(all(is.finite(d$se)), all(d$se>0), all(d$p>=0 & d$p<=1))
   d$score <- -(log(2)+pnorm(-abs(d$effect/d$se),log.p=TRUE))/log(10)
   known <- d$p >= .Machine$double.xmin
   stopifnot(all(is.finite(d$score)), all(abs(d$score[known]+log10(d$p[known]))<1e-8),
             all(d$score[!known]>=-log10(.Machine$double.xmin)))
 } else {
   d$score <- -log10(pmax(d$p,1e-300))
 }
 d
}
# Use preset label positions for highlighted features on a 558 × 651 canvas.
# The CAD panel also labels GDF15.
anchors <- list(
  egfr=list(
    protein=rbind(PGF=c(151,107),AGRN=c(151,139),INHBB=c(153,179),GIPC2=c(162,228),
                  INHBC=c(208,270),GSTA1=c(267,248),GSTA3=c(377,243),
                  GUSB=c(427,218),FBP1=c(474,189),BMP6=c(479,160),
                  DAG1=c(479,132),DNER=c(479,105),ACP1=c(448,274)),
    nmr=rbind(Creatinine=c(190,431),HDL_FC=c(252,506),HDL_C=c(389,419),HDL_CE=c(474,495))),
  uacr=list(
    protein=rbind(GIPC2=c(247,128),PGF=c(466,128),GSTA1=c(198,180),GSTA3=c(191,251),
                  DAG1=c(366,161),BMP6=c(425,194),AGRN=c(473,265),INHBB=c(469,230)),
    nmr=rbind(Creatinine=c(468,413),L_LDL_TG_pct=c(406,498),IDL_TG_pct=c(230,430),LDL_TG_pct=c(225,511))),
  slope=list(
    protein=rbind(GUSB=c(159,217),GSTA3=c(167,164),GSTA1=c(220,116),PGF=c(175,262),
                  DAG1=c(278,163),BMP6=c(393,142),INHBC=c(462,204),ACP1=c(382,253)),
    nmr=rbind(Creatinine=c(416,547),Unsaturation=c(452,410),S_HDL_TG=c(464,465),
              XL_HDL_TG_pct=c(422,506),L_HDL_TG_pct=c(209,508))),
  event=list(
    protein=rbind(DNER=c(165,266),DAG1=c(244,248),FBP1=c(191,202),BMP6=c(189,163),
                  GSTA3=c(194,117),GUSB=c(283,124),GSTA1=c(352,155),INHBC=c(399,118),
                  GIPC2=c(476,269),INHBB=c(476,235),AGRN=c(488,154),PGF=c(491,201)),
    nmr=rbind(IDL_TG_pct=c(397,500))))

anchors$CAD <- list(protein=rbind(PCSK9=c(433,139),FN1=c(471,221),NUDT5=c(265,239)),
 nmr=rbind(L_HDL_P=c(186,513),HDL_size=c(320,471),L_HDL_CE=c(185,438),L_HDL_PL=c(317,534),M_LDL_TG=c(466,493)))
anchors$T2DM <- list(
  protein=rbind(CTSB=c(156,226),TSPAN8=c(407,121),RALY=c(474,261),PAM=c(353,160),NOTCH2=c(268,191)),
  nmr=rbind(VLDL_size=c(478,444),Unsaturation=c(182,378),MUFA=c(321,478),Glucose=c(478,390),GlycA=c(360,533)))

# Reference label positions in native panel space. A label is retained only
# when its association still satisfies the display rule.
for(k in extra) {
  z<-positions[positions$trait==k,]
  g<-a$feature[a$panel==k & a$omic=="proteomics"]
  co<-cbind(322.5+432*(z$xx-.5),302-216*(z$yy-.04545)/.90909)
  rownames(co)<-z$label
  up<-z$label %in% g
  co[!up,2]<-353+216*(.95455-z$yy[!up])/.90909
  anchors[[k]]<-list(protein=co[up,,drop=FALSE],nmr=co[!up,,drop=FALSE])
}
anchors$uacr$nmr['IDL_TG_pct',1] <- 185
anchors$BMI$protein['DUSP13',] <- c(406,217)
anchors$BMI$protein['HYOU1',] <- c(393,185)
anchors$BMI$protein['CACYBP',] <- c(480,245)
anchors$CAD$protein <- rbind(anchors$CAD$protein, GDF15=c(395,104))
anchors$CAD$protein["PCSK9",] <- c(424,179)
anchors$CAD$nmr["HDL_size",] <- c(452,420)
anchors$CAD$nmr["L_HDL_PL",] <- c(316,534)
label_layer <- function(k,lab,upper,xcap,ymax) {
    xy <- anchors[[k]][[if(upper)"protein" else "nmr"]]
    stopifnot(setequal(rownames(xy),lab$feature))
    a <- lab[match(rownames(xy),lab$feature),]
    a$lx <- (xy[,1]-322.5)*xcap*1.1/216
    a$ly <- if(upper)(302-xy[,2])/216*ymax else (xy[,2]-353)/216*ymax
    b <- a
    # Route the TSPAN8 leader around the adjacent RALY point.
    if(k=='T2DM' && upper){
      idx <- which(a$feature=='TSPAN8')
      extra <- a[idx,]
      extra$effect <- b$lx[idx] <- a$effect[idx]
      extra$p_plot <- b$ly[idx] <- (302-236)/216*ymax
      b <- rbind(b,extra)
    }
    if(k=='CAD' && !upper){
      idx <- which(a$feature=='L_HDL_CE')
      extra <- a[idx,]
      extra$effect <- b$lx[idx] <- (130-322.5)*xcap*1.1/216
      extra$p_plot <- b$ly[idx] <- (535-353)/216*ymax
      b <- rbind(b,extra)
    }
    list(
      geom_segment(data=b,aes(x=effect,y=p_plot,xend=lx,yend=ly),inherit.aes=FALSE,
                   color="grey55",linewidth=if(upper).20 else .27),
      geom_label(data=a,aes(x=lx,y=ly,label=feature),inherit.aes=FALSE,
                 color="black",fill="white",label.padding=unit(.055,"lines"),
                 label.r=unit(0,"lines"),fontface="italic",linewidth=0,
                 size=if(upper)FONT_GENE_LABEL else FONT_META_LABEL))
}

panel <- function(k,d,xcap,upper=TRUE) {
    cap <- if(upper && k %in% c("egfr","uacr","slope")) 100 else 300
    if(k=="T2DM") cap <- Inf
    d$p_plot <- pmin(d$score,cap)
    # Check that the x-axis contains every effect estimate.
    stopifnot(max(abs(d$effect))<=xcap)
    y_max <- min(max(d$p_plot)*1.05,cap)
    fdr <- -log10(max(d$p[d$q<.05]))
    lab <- d[d$highlight!="Other" | (k=="CAD"&upper&d$feature=="GDF15"),]
    lab <- lab[lab$feature %in% rownames(anchors[[k]][[if(upper)"protein" else "nmr"]]),]
    cat(sprintf("%s %s: %d finite, %d q<0.05, %d highlighted, boundary P=%.8g\n",k,d$omic[1],nrow(d),sum(d$q<.05),sum(d$highlight!="Other"),10^-fdr))
    print(lab[,c("feature","effect","p","q","highlight")],row.names=FALSE)
    g <- ggplot(d,aes(x=effect,y=p_plot)) +
      geom_point(data=subset(d,highlight=="Other"),color=if(upper) GRAY_PROT else GRAY,alpha=.32,size=.6) +
      geom_vline(xintercept=0,color="grey40",linewidth=.4) +
      geom_hline(yintercept=fdr,linetype="dashed",color="black",linewidth=.4) +
      label_layer(k,lab,upper,xcap,y_max) +
      geom_point(data=subset(d,highlight=="Tier 1"),fill=TIER1_COLOR,color="grey50",size=1.8,shape=21,stroke=.25) +
      geom_point(data=d[d$feature=="GDF15" & k=="CAD" & upper,],fill="#AAAAAA",color="grey50",size=1.9,shape=21,stroke=.25) +
      geom_point(data=subset(d,highlight=="Gold"),fill=GOLD_COLOR,color="grey30",size=2,shape=21,stroke=.3) +
      labs(x=if(upper)NULL else if(k%in%c("event","T2DM","CAD")) "Log hazard ratio per SD" else "Regression coefficient per SD",y=expression(-log[10](italic(P)))) +
      theme_classic(base_size=14) +
      theme(axis.title=element_text(size=FONT_AXIS_TITLE,face="bold",color="black"),
            axis.text=element_text(size=FONT_AXIS_TEXT,color="black"),
            axis.line=element_line(color="black",linewidth=.4),
            axis.ticks=element_line(color="black",linewidth=.4),
            plot.margin=if(upper)margin(5,10,0,10) else margin(0,10,5,10),panel.grid=element_blank())
    if(upper){
      g <- g + scale_x_continuous(position="top") +
        coord_cartesian(xlim=c(-xcap,xcap),ylim=c(0,y_max))
    } else {
      breaks <- if(k=="T2DM") seq(0,ceiling(y_max/500)*500,500) else waiver()
      g <- g + scale_y_reverse(breaks=breaks) + coord_cartesian(xlim=c(-xcap,xcap),ylim=c(y_max,0))
    }
    g
}
create_miami <- function(k) {
    p <- load_panel(k,"proteomics")
    m <- load_panel(k,"metabolomics")
    # Set axis limits by panel.
    xcap <- switch(k,slope=c(.2,.4),event=c(.7,.4),CAD=c(.5,.5),T2DM=c(1,1),BMI=c(.9,2.2),TG=c(.65,1.0),HDL=c(.7,.5),LDL=c(.5,.8),SBP=c(4.8,4.8),DBP=c(4,4),egfr=c(11.5,11.5),uacr=c(14.5,14.5))
    prot <- panel(k,p,xcap[1],TRUE)
    meta <- panel(k,m,xcap[2],FALSE)
    dirs <- switch(k,slope=c("Faster Decline","Slower Decline"),event=c("Lower Risk","Higher Risk"),CAD=c("Lower Risk","Higher Risk"),T2DM=c("Lower Risk","Higher Risk"),c("Lower","Higher"))
    cols <- c("#2166AC","#B2182B")
    if(k=="slope")cols <- rev(cols)
    sep <- ggplot() +
        geom_segment(aes(x=-1.1,xend=0,y=.35,yend=.35),color=cols[1],linewidth=.6,arrow=arrow(length=unit(.15,"cm"),type="closed",ends="first")) +
        geom_segment(aes(x=0,xend=1.1,y=.35,yend=.35),color=cols[2],linewidth=.6,arrow=arrow(length=unit(.15,"cm"),type="closed",ends="last")) +
        annotate("text",x=-.5,y=.95,label=dirs[1],color=cols[1],size=FONT_DIR_LABEL,fontface="bold") +
        annotate("text",x=.5,y=.95,label=dirs[2],color=cols[2],size=FONT_DIR_LABEL,fontface="bold") +
        coord_cartesian(xlim=c(-1,1),ylim=c(0,1),clip="off") + theme_void() + theme(plot.margin=margin(-5,5,-5,5))
    prot / sep / meta + plot_layout(heights=c(1,.12,1)) +
      plot_annotation(title=labels[[k]],theme=theme(plot.title=element_text(face="bold",size=FONT_PANEL_TITLE,hjust=.5,color="black",margin=margin(b=5))))
}

export <- function(g,key,w=6,h=7) {
    path <- file.path(dest,paste0(key,".pdf"))
    if(capabilities("aqua")) quartz(type="pdf",file=path,width=w,height=h,bg="white") else if(capabilities("cairo")) cairo_pdf(filename=path,width=w,height=h,bg="white") else pdf(file=path,width=w,height=h,bg="white",useDingbats=FALSE)
    print(g); dev.off()
}
for(k in if(length(args))args else names(files))export(create_miami(k),files[[k]])
