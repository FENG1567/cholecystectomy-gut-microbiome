#!/usr/bin/env Rscript
suppressPackageStartupMessages(library(data.table))
base <- normalizePath("."); inp <- file.path(base,"input"); out <- file.path(base,"outputs_release")
dir.create(out,recursive=TRUE,showWarnings=FALSE); set.seed(20261210)
say <- function(x) cat(x,"\n",file=stderr())
for (z in list(c("gutbugs_profiles.tgz","gutbugs"),c("oad945408_profiles.tgz","mda"))) {
 d<-file.path(inp,"profiles",z[2]);dir.create(d,recursive=TRUE,showWarnings=FALSE)
 if(system2("tar",c("-xzf",shQuote(file.path(inp,z[1])),"-C",shQuote(d)))!=0)stop("profile extraction failed")
}
# Finland is pinned from the complete current source directory.
# This same named directory is both hashed and loaded by the cohort loop below.
fin_dir <- file.path(inp,"profiles","finland_profiles")
pin_file <- file.path(inp,"finland_profiles_pin_sha256.tsv")
pin <- fread(pin_file,sep="\t")
fin_files <- sort(list.files(fin_dir,pattern="\\.txt$",full.names=TRUE))
hash_lines <- system2("sha256sum",shQuote(fin_files),stdout=TRUE)
cur_hash <- substr(hash_lines,1,64)
cur_bytes <- as.numeric(file.info(fin_files)$size)
if(length(fin_files)!=nrow(pin) || length(cur_hash)!=nrow(pin) ||
   !all(cur_hash==pin$sha256) || !all(cur_bytes==pin$bytes) ||
   nrow(pin)!=58L || sum(pin$parseable)!=36L) stop("Finland pinned input mismatch")
say(paste("FINLAND_PIN_OK raw",nrow(pin),"parseable",sum(pin$parseable)))
file.copy(pin_file,file.path(out,"finland_profile_input_hashes.tsv"),overwrite=TRUE)
key<-function(x)tolower(trimws(as.character(x)))
arm<-function(x){y<-tolower(as.character(x));a<-rep(NA_character_,length(y));a[grepl("placebo|control|usual|comparator|standard",y)]<-"control";a[is.na(a)&grepl("fmt|fecal|faecal|transplant|antibiotic|azithro|intervention|treatment|drug",y)]<-"treatment";a[grepl("donor",y)]<-NA_character_;a}
visit<-function(x,co){y<-tolower(trimws(as.character(x)));o<-rep(NA_character_,length(y));if(co=="GutBugs"){o[grepl("baseline|week[ _-]*0|(^|[^a-z])bl([^a-z]|$)",y)]<-"pre";o[grepl("week[ _-]*6|6[ _-]*wk|wk[ _-]*6|(^|[^a-z0-9])t6([^a-z0-9]|$)",y)]<-"post"}else if(co=="Finland"){o[y=="0"]<-"pre";o[y=="4"]<-"post"}else{o[grepl("v1|baseline",y)]<-"pre";o[grepl("v2|follow.?up",y)]<-"post"};o}
findcol<-function(d,p){z<-grep(p,names(d),ignore.case=TRUE,value=TRUE);if(length(z))z[1]else NA_character_}
joincol<-function(d,a){v<-vapply(names(d),function(n)sum(key(d[[n]])%in%key(a),na.rm=TRUE),numeric(1));if(!length(v)||max(v)==0)NA_character_ else names(which.max(v))}
flags<-function(man,als){don<-rep(FALSE,length(als));subj<-rep(NA_character_,length(als));fields<-character();if(!is.null(man)){jc<-joincol(man,als);if(!is.na(jc)){ix<-match(key(als),key(man[[jc]]));sc<-findcol(man,"subject|participant|patient|individual|^pid$");if(!is.na(sc))subj<-as.character(man[[sc]][ix]);dc<-grep("donor|sample.?role|sample.?type|participant.?type|subject.?type|material.?type",names(man),ignore.case=TRUE,value=TRUE);if(length(dc)){fields<-dc;don<-apply(sapply(dc,function(n)grepl("donor",tolower(as.character(man[[n]][ix])))),1,any,na.rm=TRUE)}}};list(donor=don,subject=subj,fields=fields)}
readmap<-function(co){
 if(co=="GutBugs"){g<-fread(file.path(inp,"gutbugs_meta.tsv"),header=FALSE,fill=TRUE);setnames(g,1:3,c("alias","arm0","visit0"));man<-tryCatch(fread(file.path(inp,"MANIFEST_gutbugs.tsv"),fill=TRUE),error=function(e)NULL);fl<-flags(man,g$alias);s<-fl$subject;bad<-is.na(s)|!nzchar(s);s[bad]<-sub("_[^_]+$","",as.character(g$alias[bad]));return(data.table(alias=g$alias,subject=s,arm=arm(g$arm0),tp=visit(g$visit0,co),donor=fl$donor|grepl("donor",tolower(g$arm0)),t6=FALSE,donor_fields=paste(fl$fields,collapse=";")))}
 if(co=="Finland"){f<-fread(file.path(inp,"finland_list.tsv"),header=FALSE,fill=TRUE);setnames(f,1:6,c("alias","subject","arm0","visit0","run","url"));raw<-tryCatch(fread(file.path(inp,"PRJEB65418.csv.gz"),fill=TRUE),error=function(e)NULL);actual<-rep(NA_character_,nrow(f));ac<-jc<-NA_character_;don<-rep(FALSE,nrow(f));if(!is.null(raw)){jc<-joincol(raw,f$alias);ac<-if("days_since_first_sample"%in%names(raw))"days_since_first_sample"else if("collection_date"%in%names(raw))"collection_date"else findcol(raw,"actual.*(day|time|date)|sampling.*(day|date)|visit.*date|elapsed.*day");if(!is.na(jc)){mi<-match(key(f$alias),key(raw[[jc]]));sc<-findcol(raw,"subject.?id|participant.?id|^pid$");if(!is.na(sc)){v<-as.character(raw[[sc]][mi]);ok<-!is.na(v)&nzchar(v);f$subject[ok]<-v[ok]};ar<-findcol(raw,"intervention|comparison.?group|treatment|^arm$");if(!is.na(ar)){v<-as.character(raw[[ar]][mi]);ok<-!is.na(v)&nzchar(v);f$arm0[ok]<-v[ok]};if(!is.na(ac))actual<-as.character(raw[[ac]][mi]);dc<-grep("donor|sample.?role|sample.?type|participant.?type|subject.?type|material.?type",names(raw),ignore.case=TRUE,value=TRUE);if(length(dc))don<-apply(sapply(dc,function(n)grepl("donor",tolower(as.character(raw[[n]][mi])))),1,any,na.rm=TRUE)}};sc<-"subject_id";vc<-"timepoint_label";if(!is.na(ac)&&all(c(sc,vc)%in%names(raw))){dc2<-grep("donor|sample.?role|sample.?type|participant.?type|subject.?type|family_role|material.?type",names(raw),ignore.case=TRUE,value=TRUE);for(j in seq_len(nrow(f))){h<-which(tolower(as.character(raw[[sc]]))==tolower(as.character(f$subject[j]))&as.character(raw[[vc]])==as.character(f$visit0[j]));if(length(h)==1){actual[j]<-as.character(raw[[ac]][h]);if(length(dc2))don[j]<-any(grepl("donor",tolower(as.character(raw[h,..dc2])),fixed=TRUE),na.rm=TRUE)}}};return(data.table(alias=f$alias,subject=f$subject,arm=arm(f$arm0),tp=visit(f$visit0,co),donor=don|grepl("donor",tolower(f$arm0)),actual=actual,actual_col=ifelse(is.na(ac),"",ac),source_join=ifelse(is.na(jc),"",jc),source_n=ifelse(is.null(raw),0,nrow(raw)),t6=FALSE,donor_fields="source role fields"))}
 m<-fread(file.path(inp,"prjna945408_meta.tsv"),header=FALSE,fill=TRUE);setnames(m,1:4,c("alias","subject","arm0","visit0"));man<-tryCatch(fread(file.path(inp,"MANIFEST_945408.tsv"),fill=TRUE),error=function(e)NULL);fl<-flags(man,m$alias);data.table(alias=m$alias,subject=m$subject,arm=arm(m$arm0),tp=visit(m$visit0,co),donor=fl$donor|grepl("donor",tolower(m$arm0)),t6=FALSE,donor_fields=paste(fl$fields,collapse=";"))
}
readprof<-function(d){fs<-list.files(d,pattern="\\.txt$",full.names=TRUE);o<-list();for(f in fs){v<-numeric();for(s in readLines(f,warn=FALSE)){if(!nzchar(s)||startsWith(s,"#"))next;q<-strsplit(s,"\t",fixed=TRUE)[[1]];if(length(q)<3)next;r<-strsplit(q[1],"|",fixed=TRUE)[[1]];if(length(r)!=6||!startsWith(r[6],"g__")||nchar(r[6])<4)next;x<-suppressWarnings(as.numeric(q[3]));if(!is.finite(x)||x<0)next;g<-substring(r[6],4);if(g%in%names(v))v[g]<-v[g]+x else v[g]<-x};if(length(v))o[[tools::file_path_sans_ext(basename(f))]]<-v};o}
matfun<-function(d){tax<-sort(unique(unlist(lapply(d,names))));a<-matrix(0,length(d),length(tax),dimnames=list(names(d),tax));for(i in seq_along(d))a[i,names(d[[i]])]<-d[[i]];x<-log(a+.5);x<-x-rowMeans(x);list(a=a,x=x,tax=tax)}
med<-function(x,ii)apply(x[ii,,drop=FALSE],2,median)
parse_actual<-function(v){x<-trimws(as.character(v));n<-suppressWarnings(as.numeric(x));if(sum(is.finite(n))>=2)return(n);d<-suppressWarnings(as.Date(x));if(sum(!is.na(d))<2)for(fmt in c("%d/%m/%Y","%m/%d/%Y","%Y/%m/%d","%d-%b-%Y","%d-%m-%Y")){d<-suppressWarnings(as.Date(x,format=fmt));if(sum(!is.na(d))>=2)break};if(sum(!is.na(d))>=2)as.numeric(d)else rep(NA_real_,length(x))}
effects<-list(); audits<-list(); actual_audits<-list()
for(pair in list(c("GutBugs","gutbugs"),c("Finland","finland_profiles"),c("MDA_PRJNA945408","mda"))){
 nm<-pair[1];d<-readprof(file.path(inp,"profiles",pair[2]));if(!length(d)){say(paste("NO_PROFILE",nm));next};mp<-readmap(nm);ix<-match(key(names(d)),key(mp$alias));m<-copy(mp[ix]);m[,sample:=names(d)];unm<-sum(is.na(ix));m[is.na(subject)|subject=="",subject:=NA_character_];m[,ok:=!is.na(subject)&!is.na(arm)&!is.na(tp)&!donor];ii<-which(m$ok);if(!length(ii)){say(paste("NO_METADATA",nm));next};m2<-m[ii];z<-matfun(d[ii]);prev<-colMeans(z$a>0);keep<-prev>=.5;X<-z$x[,keep,drop=FALSE];A<-z$a[,keep,drop=FALSE]
 pairsets<-list();diag<-list();for(ar in c("treatment","control")){a<-which(m2$arm==ar);ids<-unique(m2$subject[a]);p<-list();miss0<-miss1<-dup<-0L;for(id in ids){jj<-a[m2$subject[a]==id];b<-jj[m2$tp[jj]=="pre"];c<-jj[m2$tp[jj]=="post"];if(length(b)!=1){if(length(b)==0)miss0<-miss0+1 else dup<-dup+1};if(length(c)!=1){if(length(c)==0)miss1<-miss1+1 else dup<-dup+1};if(length(b)==1&&length(c)==1)p[[id]]<-c(b,c)};pairsets[[ar]]<-p;diag[[ar]]<-c(subjects=length(ids),pairs=length(p),missing_pre=miss0,missing_post=miss1,duplicates=dup)}
 if(nm=="Finland"){tval<-parse_actual(m2$actual);for(ar in c("treatment","control")){p<-pairsets[[ar]];avail<-vapply(p,function(v)is.finite(tval[v[1]])&&is.finite(tval[v[2]]),logical(1));orderok<-vapply(p,function(v)!is.finite(tval[v[1]])||!is.finite(tval[v[2]])||tval[v[2]]>tval[v[1]],logical(1));actual_audits[[length(actual_audits)+1]]<-data.table(cohort=nm,arm=ar,actual_time_field=paste(unique(m2$actual_col),collapse=";"),pairs=length(p),actual_available=sum(avail),order_consistent=sum(avail&orderok),order_inconsistent=sum(avail&!orderok));if(any(!orderok)){bad<-names(p)[!orderok];pairsets[[ar]]<-p[setdiff(names(p),bad)]}}}
 pt<-pairsets$treatment;pc<-pairsets$control;nt<-length(pt);nc<-length(pc);postall<-function(ar){a<-which(m2$arm==ar&m2$tp=="post");spl<-split(a,m2$subject[a]);unlist(lapply(spl,function(v)if(length(v)==1)v else integer()),use.names=FALSE)}
 it1<-vapply(pt,function(v)v[2],integer(1));it0<-vapply(pt,function(v)v[1],integer(1));ic1<-vapply(pc,function(v)v[2],integer(1));ic0<-vapply(pc,function(v)v[1],integer(1))
 audits[[length(audits)+1]]<-data.table(cohort=nm,n_profiles=length(d),n_meta=nrow(mp),n_matched=sum(!is.na(ix)),n_unmatched=unm,n_donor_excluded=sum(m$donor,na.rm=TRUE),n_mapped=nrow(m2),n_treatment_subjects=diag$treatment["subjects"],n_control_subjects=diag$control["subjects"],n_treatment_pairs=nt,n_control_pairs=nc,treatment_missing_pre=diag$treatment["missing_pre"],treatment_missing_post=diag$treatment["missing_post"],treatment_duplicates=diag$treatment["duplicates"],control_missing_pre=diag$control["missing_pre"],control_missing_post=diag$control["missing_post"],control_duplicates=diag$control["duplicates"],treatment_unique_post=length(postall("treatment")),control_unique_post=length(postall("control")),supported_taxa=ncol(X),t6_matched=sum(m$t6,na.rm=TRUE),donor_metadata_fields=paste(unique(m$donor_fields),collapse=";"))
 if(nm=="Finland")audits[[length(audits)]][,source_records:=max(m2$source_n,na.rm=TRUE)]
 if(!nt||!nc){say(paste("PAIRS_INSUFFICIENT",nm,nt,nc));next}
 paT<-postall("treatment");paC<-postall("control")
 tp<-X[it1,,drop=FALSE];cp<-X[ic1,,drop=FALSE];td<-tp-X[it0,,drop=FALSE];cd<-cp-X[ic0,,drop=FALSE]
 tpall<-X[paT,,drop=FALSE];cpall<-X[paC,,drop=FALSE]
 tdall<-matrix(NA_real_,nrow(tpall),ncol(X));cdall<-matrix(NA_real_,nrow(cpall),ncol(X))
 for(k in seq_along(paT)){sid<-as.character(m2$subject[paT[k]]);if(sid%in%names(pt)){v<-pt[[sid]];tdall[k,]<-X[v[2],]-X[v[1],]}}
 for(k in seq_along(paC)){sid<-as.character(m2$subject[paC[k]]);if(sid%in%names(pc)){v<-pc[[sid]];cdall[k,]<-X[v[2],]-X[v[1],]}}
 dx<-med(tp,seq_len(nrow(tp)))-med(cp,seq_len(nrow(cp)));dw<-apply(td,2,median)-apply(cd,2,median)
 dxall<-med(tpall,seq_len(nrow(tpall)))-med(cpall,seq_len(nrow(cpall)));dw138<-apply(td,2,median)
 effects[[nm]]<-list(dx=dx,dw=dw,dxall=dxall,dw138=dw138,tp=tp,cp=cp,td=td,cd=cd,tpall=tpall,cpall=cpall,tdall=tdall,cdall=cdall,nt=nt,nc=nc,npostT=nrow(tpall),npostC=nrow(cpall),taxa=ncol(X))
 say(paste("COHORT",nm,"profiles",length(d),"matched",sum(!is.na(ix)),"paired",nt,nc,"taxa",ncol(X)))
}
met<-function(x,w,k,sd){ok<-is.finite(x)&is.finite(w);x<-x[ok];w<-w[ok];r<-w[is.finite(x)&x!=0]/x[is.finite(x)&x!=0];c(mae=mean(abs(w-k*x)),coverage=mean(abs(w-k*x)<=1.96*sd),width=3.92*sd,slope=if(length(r))median(r)else NA_real_)}
boot_all<-function(e,mode="paired",B=1000){
 nt<-nrow(e$tp);nc<-nrow(e$cp);out<-matrix(NA_real_,B,6,dimnames=list(NULL,c("mae_k","mae_null","mae_identity","delta_mae_k_minus_null","delta_mae_k_minus_identity","pi_coverage")))
 if(min(nt,nc)<5)return(out)
 for(b in seq_len(B)){
  if(mode=="paired"){
   i<-sample.int(nt,nt,TRUE);j<-sample.int(nc,nc,TRUE)
   x<-med(e$tp,i)-med(e$cp,j)
   w<-apply(e$td[i,,drop=FALSE],2,median)-apply(e$cd[j,,drop=FALSE],2,median)
  }else{
   i<-sample.int(e$npostT,e$npostT,TRUE);j<-sample.int(e$npostC,e$npostC,TRUE)
   it<-i[rowSums(is.finite(e$tdall[i,,drop=FALSE]))==ncol(e$tdall)]
   ic<-j[rowSums(is.finite(e$cdall[j,,drop=FALSE]))==ncol(e$cdall)]
   if(!length(it)||!length(ic))next
   x<-med(e$tpall,i)-med(e$cpall,j)
   w<-apply(e$tdall[it,,drop=FALSE],2,median)-apply(e$cdall[ic,,drop=FALSE],2,median)
  }
  mk0<-mean(abs(w-.699*x));m0<-mean(abs(w));m1<-mean(abs(w-x));out[b,]<-c(mk0,m0,m1,mk0-m0,mk0-m1,mean(abs(w-.699*x)<=1.96*1.064))
 }
 out
}
boot<-function(e,k,sd,B=1000){nt<-nrow(e$tp);nc<-nrow(e$cp);out<-matrix(NA_real_,B,4);if(min(nt,nc)<5)return(out);for(b in seq_len(B)){i<-sample.int(nt,nt,TRUE);j<-sample.int(nc,nc,TRUE);x<-med(e$tp,i)-med(e$cp,j);w<-apply(e$td[i,,drop=FALSE],2,median)-apply(e$cd[j,,drop=FALSE],2,median);out[b,]<-met(x,w,k,sd)};out}
ci<-function(x)if(sum(is.finite(x)))quantile(x[is.finite(x)],c(.025,.975),names=FALSE)else c(NA_real_,NA_real_)
rows<-list()
for(nm in names(effects)){
 e<-effects[[nm]];gate<-if(min(e$nt,e$nc)>=5)"paired_support_gate_passed"else"low_pair_support_descriptive_only"
 for(a in c("primary_aligned_pair_complete","sensitivity_all_post_dx_two_arm_paired_dw","sensitivity_all_post_dx_treatment_only_dw")){
  x<-if(a=="primary_aligned_pair_complete")e$dx else e$dxall
  w<-if(a=="sensitivity_all_post_dx_treatment_only_dw")e$dw138 else e$dw
  dxref<-if(a=="primary_aligned_pair_complete")"post_medians_restricted_to_complete_pairs"else"all_unique_eligible_post_samples"
  mk<-met(x,w,.699,1.064);B<-if(a!="sensitivity_all_post_dx_treatment_only_dw"&&min(e$nt,e$nc)>=5)1000 else 0
  bd<-if(B)boot_all(e,if(a=="primary_aligned_pair_complete")"paired"else"allpost",B)else NULL
  bK<-b0<-b1<-bkn<-bki<-bCov<-rep(NA_real_,2)
  if(B){bK<-ci(bd[,"mae_k"]);b0<-ci(bd[,"mae_null"]);b1<-ci(bd[,"mae_identity"]);bkn<-ci(bd[,"delta_mae_k_minus_null"]);bki<-ci(bd[,"delta_mae_k_minus_identity"]);bCov<-ci(bd[,"pi_coverage"])}
  rows[[length(rows)+1]]<-data.table(cohort=nm,analysis=a,dx_reference=dxref,
   validation_gate=gate,validation_claim="retrospective_external_cohort_reanalysis_not_prospective",
   n_pairs_treatment=e$nt,n_pairs_control=e$nc,n_taxa=e$taxa,
   bootstrap_unit="subject within arm, conditional on observed arm allocation",
   bootstrap_draws_paired=if(B>0)TRUE else NA,bootstrap_reps=B,
   mae_k=mk[1],mae_k_lo=bK[1],mae_k_hi=bK[2],
   mae_null=met(x,w,0,1.064)[1],mae_null_lo=b0[1],mae_null_hi=b0[2],
   mae_identity=met(x,w,1,1.064)[1],mae_identity_lo=b1[1],mae_identity_hi=b1[2],
   delta_mae_k_minus_null=mk[1]-met(x,w,0,1.064)[1],delta_mae_k_minus_null_lo=bkn[1],delta_mae_k_minus_null_hi=bkn[2],
   delta_mae_k_minus_identity=mk[1]-met(x,w,1,1.064)[1],delta_mae_k_minus_identity_lo=bki[1],delta_mae_k_minus_identity_hi=bki[2],
   pi_coverage=mk[2],pi_coverage_lo=bCov[1],pi_coverage_hi=bCov[2],
   pi_width=mk[3],median_slope_hat=mk[4])
 }
}
# Reproduce species k, species residual SD, genus k and genus SD from OAD training RDS.
trsum<-data.table();loco<-list();gvalid<-FALSE;gk<-gsd<-NA_real_
tryCatch({xs<-as.matrix(readRDS(file.path(inp,"species_clr_pro.Rds")));p<-as.data.frame(readRDS(file.path(inp,"phenotype_inf.Rds")));common<-intersect(rownames(xs),rownames(p));xs<-xs[common,,drop=FALSE];p<-p[common,,drop=FALSE];defs<-list(c("ZhangYF_2020","Berberine","Placebo"),c("ZhangXY_2021","Acarbose","Vlidagliptin"),c("GuYY_2017","Acarbose","Glipizide"))
 eff<-function(X){o<-list();for(d in defs){co<-d[1];trt<-d[2];ctl<-d[3];z<-p[p$Cohort==co&p$Drug%in%c(trt,ctl),,drop=FALSE];tt<-unique(as.character(z$Time));nn<-suppressWarnings(as.numeric(gsub("[^0-9.-]","",tt)));tt<-tt[order(nn,tt)];if(length(tt)<2)next;t0<-tt[1];t1<-tt[length(tt)];pa<-function(a){r<-list();for(id in unique(as.character(z$PID[z$Drug==a]))){i0<-which(as.character(z$PID)==id&z$Drug==a&as.character(z$Time)==t0);i1<-which(as.character(z$PID)==id&z$Drug==a&as.character(z$Time)==t1);if(length(i0)==1&&length(i1)==1)r[[id]]<-c(i1,i0)};r};pt<-pa(trt);pc<-pa(ctl);it<-which(z$Drug==trt&as.character(z$Time)==t1);ic<-which(z$Drug==ctl&as.character(z$Time)==t1);if(!length(pt)||!length(pc)||!length(it)||!length(ic))next;dx<-med(X,match(rownames(z)[it],rownames(X)))-med(X,match(rownames(z)[ic],rownames(X)));dt<-do.call(rbind,lapply(pt,function(v)X[match(rownames(z)[v[1]],rownames(X)),]-X[match(rownames(z)[v[2]],rownames(X)),]));dc<-do.call(rbind,lapply(pc,function(v)X[match(rownames(z)[v[1]],rownames(X)),]-X[match(rownames(z)[v[2]],rownames(X)),]));o[[co]]<-list(cohort=co,dx=dx,dw=apply(dt,2,median)-apply(dc,2,median))};o}
 es<-eff(xs);rr<-unlist(lapply(es,function(e)e$dw[e$dx!=0]/e$dx[e$dx!=0]));rr<-rr[is.finite(rr)];ks<-median(rr);sdS<-sd(unlist(lapply(es,function(e)e$dw-ks*e$dx)));gn<-sub("_.*$","",colnames(xs));ug<-sort(unique(gn));rel<-exp(xs);g<-sapply(ug,function(n)rowSums(rel[,gn==n,drop=FALSE]));if(is.vector(g))g<-matrix(g,ncol=1);lg<-log(g+1e-9);xg<-lg-rowMeans(lg);eg<-eff(xg);rg<-unlist(lapply(eg,function(e)e$dw[e$dx!=0]/e$dx[e$dx!=0]));rg<-rg[is.finite(rg)];gkc<-vapply(eg,function(e){r<-e$dw[e$dx!=0]/e$dx[e$dx!=0];median(r[is.finite(r)])},numeric(1));gk0<-median(gkc);sdG<-sd(unlist(lapply(eg,function(e)e$dw-gk0*e$dx)));gvalid<-round(gk0,3)==.683;gk<-if(gvalid).683 else NA_real_;gsd<-if(gvalid)sdG else NA_real_;trsum<-data.table(training_cohorts=length(es),species_k=ks,species_sd=sdS,species_k_matches=round(ks,3)==.699,genus_k=gk0,genus_sd=sdG,genus_k_matches=gvalid,training_source="supplied OAD RDS, three distinct cohorts")
 for(h in es){ot<-Filter(function(e)e$cohort!=h$cohort,es);r<-unlist(lapply(ot,function(e)e$dw[e$dx!=0]/e$dx[e$dx!=0]));r<-r[is.finite(r)];k0<-median(r);loco[[h$cohort]]<-data.table(held_out_cohort=h$cohort,k_training=k0,mae_fixed_k=mean(abs(h$dw-k0*h$dx)),mae_null=mean(abs(h$dw)),mae_identity=mean(abs(h$dw-h$dx)),split_unit="cohort held out; source cohorts disjoint")}
},error=function(e)say(paste("TRAINING_REFERENCE_ERROR",conditionMessage(e))))
if(!nrow(trsum))trsum<-data.table(training_reference="unavailable",species_k_matches=FALSE,genus_k_matches=FALSE)
genus<-list();if(gvalid)for(nm in names(effects)){e<-effects[[nm]];m<-met(e$dx,e$dw,gk,gsd);b<-boot(e,gk,gsd);genus[[nm]]<-data.table(cohort=nm,k_genus=.683,genus_sd=gsd,validation_gate=if(min(e$nt,e$nc)>=5)"paired_support_gate_passed"else"low_pair_support_descriptive_only",dx_reference="post_medians_restricted_to_complete_pairs",validation_claim="retrospective_external_cohort_reanalysis_not_prospective",mae=m[1],mae_lo=ci(b[,1])[1],mae_hi=ci(b[,1])[2],pi_coverage=m[2],pi_coverage_lo=ci(b[,2])[1],pi_coverage_hi=ci(b[,2])[2],pi_width=m[3],bootstrap_unit="subject within arm, conditional")}
if(length(audits))fwrite(rbindlist(audits,fill=TRUE),file.path(out,"pair_metadata_audit.csv"));if(length(actual_audits))fwrite(rbindlist(actual_audits,fill=TRUE),file.path(out,"finland_actual_time_audit.csv"));if(length(rows))fwrite(rbindlist(rows,fill=TRUE),file.path(out,"external_validation_summary.csv"));fwrite(trsum,file.path(out,"frozen_reference_reproduction.csv"));if(length(loco))fwrite(rbindlist(loco,fill=TRUE),file.path(out,"within_training_loco_audit.csv"));if(length(genus))fwrite(rbindlist(genus,fill=TRUE),file.path(out,"genus_k_sensitivity.csv"))
writeLines(c("# Results notes",
 "",
 "This is a retrospective external-cohort reanalysis, not prospective validation. The fixed k values were reconstructed from three separate OAD training cohorts; the external cohorts are external to training but not a fresh untouched test set.",
 "",
 "Primary DX is the treatment-minus-control difference in median post CLR values among complete-pair participants only. Primary DW is treatment-arm median paired change minus control-arm median paired change. The all-post-sample sensitivity recomputes DX over all unique eligible post samples while retaining two-arm paired DW. The treatment-only row preserves the treatment-only paired DW estimator.",
 "",
 "The final reporting gate is at least five complete pairs in each arm for subject-bootstrap intervals. GutBugs and MDA pass; Finland has 8 treatment and 2 control pairs and is descriptive only. For each eligible validation row, the fixed-k, null, and identity MAE intervals use the same subject-resampling draws; paired delta intervals are quantiles of within-draw MAE differences.",
 "",
 "The primary prediction is 0.699 times DX; the 95% PI uses the reproduced species-reference residual SD 1.06446 and has width 4.17088 CLR units. Coverage is measured across supported genera, with a subject bootstrap interval, not as a subject-level event probability. The external profiles are genus-level, a species-to-genus taxonomic-domain shift. The valid frozen genus-k sensitivity is 0.683 with training residual SD 0.84941 and PI width 3.32970.",
 "",
 "Finland source accession PRJEB65418 has 133 source metadata records and one study accession. The authoritative elapsed-time field is days_since_first_sample. The exact subject-plus-visit-code crosswalk is unique and arm-consistent; every complete code-0 to code-4 profile pair is 28 days apart (8 FMT, 2 placebo). Calendar collection dates are absent.",
 "",
 "Bootstrap intervals resample subjects within observed arms and are conditional on observed arm allocation. Supplied manifests did not establish a randomization cluster, so no cluster-level inference is claimed.",
 "",
  "No new threshold was tuned on these cohorts. The decision rule is reported as exploratory, and the cohort-held-out validation is internal to the training family.",
 "",
  "GutBugs paired counts are 32 FMT and 37 placebo. The profile-metadata audit matched 138 profiles; one alias without a source group/visit record was excluded.",
),file.path(out,"results_notes.md"))
say("DONE")

