a <- commandArgs(trailingOnly=TRUE)
r <- a[1]
src <- a[2]
o <- file.path(r,"independent")
stopifnot(dir.create(o))
txt <- function(x) read.delim(x,check.names=FALSE,quote="",comment.char="",na.strings=c("","NA"))
p <- txt(file.path(r,"live","profiles.tsv"))
g <- txt(file.path(r,"live","files.tsv"))
u <- txt(file.path(src,"candidate_urls.tsv"))
H <- txt(file.path(src,"sampling_frame.tsv"))
f <- txt(file.path(r,"analysis","strata.tsv"))
x <- txt(file.path(r,"analysis","weights.tsv"))
neg <- txt(file.path(r,"live","rotated.tsv"))
stopifnot(identical(g$batch,u$batch),!anyDuplicated(g$batch),nrow(g)==60L,nrow(p)==174L,!anyDuplicated(p$profile))
hit <- p$finite==12328L & !is.na(p$max_integer)&p$max_integer<=1e-5&p$max_displayed>1e-5
stopifnot(identical(as.logical(hit),p$verdict=="integer_only"),all(p$map_fail[hit]==0L),all(p$map_n[hit]==12326L))
success <- sapply(g$key,function(k)all(hit[p$key==k]))
stopifnot(all(success==(g$status=="integer_only")),all(neg$query!=neg$other),setequal(neg$query,p$profile[hit]),all(neg$verdict=="neither"))
w <- H$n_batches[match(g$stratum,H$stratum)]/12
aw <- w*g$batch_size
stopifnot(max(abs(aw-u$address_weight))<1e-10)
lo <- function(k,n,alpha){
 if(k==0)return(0)
 q <- k/n
 objective <- function(p){
  val <- k*log(p/q)
  if(k<n) val <- val+(n-k)*log((1-p)/(1-q))
  exp(val)-alpha
 }
 uniroot(objective,c(1e-9,q),tol=1e-13)$root
}
f$Rbound <- mapply(lo,f$integer_only,f$drawn,.01)
stopifnot(all(abs(f$Rbound-f$bound_simultaneous)<1e-10))
num <- c(selected=nrow(g),confirmed=sum(success),n_columns=nrow(p),comparable=sum(hit),entries=sum(p$n[hit]),over=sum(p$fail_displayed[hit]),transferred=sum(p$map_n[hit]),transfer_over=sum(p$map_fail[hit]),matched=sum(p$scalar_ok[hit]),rotations=nrow(neg),pairs=choose(sum(hit),2),address=weighted.mean(success,aw),batch=weighted.mean(success,w),bound=weighted.mean(f$Rbound,f$batches))
stopifnot(max(abs(x$missing_as_no-num[c("address","batch")]))<1e-11, num['entries']==2108088,num['over']==2108012,num['transferred']==2107746)
write.table(data.frame(metric=names(num),value=unname(num)),file.path(o,'recheck.tsv'),row.names=FALSE,quote=FALSE,sep='\t')
writeLines(c("Aggregate arithmetic only. Not a separate retrieval or an independent laboratory.",capture.output(sessionInfo())),file.path(o,"session.txt"))
print(num)