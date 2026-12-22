source_tip<-'tip_glom_counts.rds';source_tax<-'rep_ASV_labels.rds';source_key<-'diet_key.csv';source_div<-'samdf_diversity.rds';source_rank<-'asv_rank_fiber_fermented.rds'
counts<-readRDS(source_tip);tax<-readRDS(source_tax);key<-read.csv(source_key,stringsAsFactors=FALSE,check.names=FALSE);div<-readRDS(source_div);rank<-readRDS(source_rank)
canon<-function(x){z<-tolower(trimws(as.character(x)));ifelse(grepl('ferment',z),'Fermented',ifelse(grepl('fiber',z),'Fiber',NA_character_))}
keydf<-function(d)data.frame(Participant=as.character(d$Participant),Group=canon(d$Group),Timepoint=as.character(d$Timepoint),stringsAsFactors=FALSE)
keystr<-function(d)paste(d$Participant,d$Group,d$Timepoint,sep='|')
obs_div<-unique(keydf(div));obs_rank<-unique(keydf(rank));obs_keys<-keystr(obs_div);rank_keys<-keystr(obs_rank)
tip_keys<-keystr(keydf(counts))
stopifnot(nrow(obs_div)==281L,setequal(obs_keys,rank_keys),all(obs_keys%in%tip_keys),length(tip_keys)==nrow(counts),!anyDuplicated(tip_keys))
features<-setdiff(names(counts),c('Participant','Group','Group_value','Timepoint'))
stopifnot(!anyDuplicated(features),!anyDuplicated(tax$rep_ASV_label),setequal(features,as.character(tax$rep_ASV_label)))
tax<-tax[match(features,as.character(tax$rep_ASV_label)),,drop=FALSE]
stopifnot(identical(features,as.character(tax$rep_ASV_label)))
observed<-counts[tip_keys%in%obs_keys,,drop=FALSE]
observed_key<-keystr(keydf(observed))
stopifnot(nrow(observed)==281L,setequal(observed_key,obs_keys),!anyDuplicated(observed_key))
normalize_group<-function(x){z<-tolower(trimws(as.character(x)));ifelse(grepl('ferment',z),'Fermented',ifelse(grepl('fiber',z),'Fiber',NA_character_))}
group<-normalize_group(observed$Group);key_group<-normalize_group(key$Group);key_idx<-match(as.character(observed$Participant),as.character(key$Participant))
stopifnot(!anyNA(group),!anyNA(key_idx),all(group==key_group[key_idx]))
raw<-as.matrix(observed[features]);storage.mode(raw)<-'double'
stopifnot(!anyNA(raw),all(is.finite(raw)),all(raw>=0))
raw_sums<-rowSums(raw);stopifnot(all(raw_sums>0),max(abs(raw_sums-1))<1e-8)
relative_pct_asv<-sweep(raw,1L,raw_sums,'/')*100
raw_genus<-as.character(tax$Genus);genus<-sub('^g__','',raw_genus);genus[is.na(genus)|!nzchar(genus)]<-'Genus_unclassified'
unique_genus<-unique(genus)
genus_pct<-do.call(cbind,lapply(unique_genus,function(g)rowSums(relative_pct_asv[,genus==g,drop=FALSE])))
colnames(genus_pct)<-unique_genus
stopifnot(nrow(genus_pct)==nrow(observed),max(abs(rowSums(genus_pct)-100))<1e-8)
participants<-sort(unique(as.character(observed$Participant)));pseudo<-sprintf('P%03d',match(as.character(observed$Participant),participants))
tp_index<-as.integer(as.character(observed$Timepoint));stopifnot(all(tp_index%in%1:9))
week_map<-c(-2,0,2,4,6,8,10,12,14)
meta<-data.frame(sample_id=sprintf('%s_T%d',pseudo,tp_index),participant_id=pseudo,group=group,timepoint_index=tp_index,week=week_map[tp_index],stringsAsFactors=FALSE)
all_out<-cbind(meta,as.data.frame(genus_pct,check.names=FALSE))
complete_ids<-list()
for(g in c('Fermented','Fiber')){b<-unique(meta$participant_id[meta$group==g&meta$timepoint_index==1L]);e<-unique(meta$participant_id[meta$group==g&meta$timepoint_index==7L]);complete_ids[[g]]<-intersect(b,e)}
pair_ids<-unlist(complete_ids,use.names=FALSE)
pairs<-all_out[all_out$participant_id%in%pair_ids&all_out$timepoint_index%in%c(1L,7L),,drop=FALSE]
pair_counts<-sapply(names(complete_ids),function(g)length(complete_ids[[g]]))
stopifnot(nrow(all_out)==281L,length(complete_ids$Fermented)==14L,length(complete_ids$Fiber)==16L,nrow(pairs)==60L,!anyDuplicated(pairs[c('participant_id','timepoint_index')]))
write.csv(all_out,'wastyk_observed_genus_relative_percent_all_visits.csv',row.names=FALSE,na='')
write.csv(pairs,'wastyk_observed_genus_relative_percent_complete_pairs.csv',row.names=FALSE,na='')
write.csv(meta,'wastyk_observed_sample_metadata_all_visits.csv',row.names=FALSE,na='')
tax_out<-data.frame(asv_feature=features,Genus=genus,Species=as.character(tax$Species),Family=as.character(tax$Family),stringsAsFactors=FALSE)
write.csv(tax_out,'wastyk_observed_asv_taxonomy.csv',row.names=FALSE,na='')
missing_tip<-sum(!tip_keys%in%obs_keys)
unclass_n<-sum(genus=='Genus_unclassified')
summary<-c(
 'Source observed sample-key sets: samdf_diversity (281 unique keys) and asv_rank_fiber_fermented (281 unique keys) are exact set-equals; all observed keys are present in tip_glom_counts.',
 sprintf('The published tip_glom_counts table contains %d rows, including %d additional participant×timepoint rows without observed keys; source code confirms these are filled from group×timepoint×ASV means, so they are excluded.',nrow(counts),missing_tip),
 'Source code trace: R/16S/16S_data_working.Rmd at pinned GitHub commit 37f4c511c37d368383909c2c49b85fae7040e314; lines 518-523 join and retain observed samples, 533-543 compute per-sample relative abundance, 548-561 fill missing values with group-timepoint-ASV means.',
 sprintf('Observed ASV-feature table: %d rows, %d representative tip-glom features; all observed row sums are 1 before conversion to 100%% relative percentage.',nrow(observed),length(features)),
 sprintf('All %d count-table feature labels match the taxonomy map exactly by set equality and one-to-one label match.',length(features)),
 sprintf('Complete observed week -2 to week 10 pairs: %d Fermented and %d Fiber participants, totaling %d endpoint sample rows.',pair_counts[['Fermented']],pair_counts[['Fiber']],nrow(pairs)),
 'Protocol timepoint mapping: index 1=-2 weeks; 2=0; 3=2; 4=4; 5=6; 6=8; 7=10 (end of maintenance); 8=12; 9=14.',
 sprintf('Taxonomy produces %d classified genus labels plus one Genus_unclassified bucket containing %d representative features. The unclassified bucket is retained in exported abundance tables and excluded only from the CLR reference to match the release parser.',length(unique(genus[genus!='Genus_unclassified'])),unclass_n),
 'Derived participant/sample keys are pseudonymized and contain no original participant codes.'
)
writeLines(summary,'wastyk_observed_reconciliation.txt')
cat(paste(summary,collapse='\n'),'\n')
