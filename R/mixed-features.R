# Private exact Euclidean feature geometry with indexed nonzero coordinates.
# No category hashing, level truncation, full N x levels matrix or N x N
# distance matrix is needed by native farthest grouping.
la_index_sum <- function(value,index,n) {
 out<-numeric(n)
 if(length(value)) {
  z<-rowsum(value,index,reorder=FALSE)
  out[as.integer(rownames(z))]<-as.numeric(z)
 }
 out
}
la_count_coordinates <- function(i,j,n,p) {
 if(!length(i))return(list(i=integer(),j=integer(),x=numeric(),p=p))
 o<-order(j,i);i<-i[o];j<-j[o]
 start<-which(c(TRUE,diff(i)!=0|diff(j)!=0))
 list(i=as.integer(i[start]),j=as.integer(j[start]),x=as.numeric(diff(c(start,length(i)+1L))),p=p)
}
la_numeric_features_indexed <- function(x,features,window) {
 ids<-x$subjects$id;vars<-x$dictionary$variable;m<-x$measurements
 owner<-match(x$episodes$id[match(m$episode_id,x$episodes$episode_id)],ids)
 index<-split(seq_len(nrow(m)),factor(owner,levels=seq_along(ids)))
 episodes<-tabulate(match(x$episodes$id,ids),nbins=length(ids));cuts<-seq(window[1],window[2],length.out=5)
 rows<-if(!length(vars))NULL else lapply(seq_along(ids),function(i) {
  answer<-c(episodes=episodes[i]);unit<-m[index[[i]],,drop=FALSE]
  for(v in vars) {
   d<-unit[unit$variable==v,,drop=FALSE];z<-d[d$status=='observed',,drop=FALSE];z<-z[order(z$time),,drop=FALSE]
   value<-z$value;time<-z$time;dt<-time-mean(time)
   a<-c(count=nrow(z),missing=sum(d$status!='observed'),mean=if(length(value))mean(value)else 0,
    sd=if(length(value)>1)stats::sd(value)else 0,min=if(length(value))min(value)else 0,max=if(length(value))max(value)else 0)
   if(features=='temporal') {
    slope<-if(length(time)>1&&sum(dt^2)>0)sum(dt*(value-mean(value)))/sum(dt^2)else 0
    gap<-diff(sort(unique(time)))
    a<-c(a,slope=slope,span=if(length(time))diff(range(time))else 0,
     mean_gap=if(length(gap))mean(gap)else 0,roughness=if(length(value)>1)mean(diff(value)^2)else 0)
    for(j in 1:4) {at<-time>=cuts[j]&time<cuts[j+1]
     a<-c(a,stats::setNames(c(sum(at),if(any(at))mean(value[at])else 0),paste0(c('count','mean'),'_window',j)))}
   }
   answer<-c(answer,stats::setNames(a,paste(v,names(a),sep=':')))
  }
  answer
 })
 f<-if(is.null(rows))matrix(episodes,ncol=1,dimnames=list(NULL,"episodes"))else do.call(rbind,rows)
 if(any(!is.finite(f)))stop('Numeric feature overflow; rescale observed inputs.')
 spread<-apply(f,2,stats::sd);spread[!is.finite(spread)|spread==0]<-1
 f<-sweep(sweep(f,2,colMeans(f),'-'),2,spread,'/')
 if(any(!is.finite(f)))stop('Numeric feature scaling overflow.')
 f
}
la_pack_features <- function(dense,coordinates,metric) {
 n<-nrow(dense);i<-coordinates$i;j<-coordinates$j;value<-coordinates$x;p<-coordinates$p
 dense_extra<-list()
 if(metric=='standardized_counts'&&p) {
  count<-tabulate(j,nbins=p);mean<-la_index_sum(value,j,p)/n
  # This formula includes implicit zero entries without subtracting nearly
  # equal raw second moments. Frequent columns are centered explicitly.
  variance<-(la_index_sum((value-mean[j])^2,j,p)+(n-count)*mean^2)/(n-1)
  spread<-sqrt(pmax(0,variance));active<-is.finite(spread)&spread>0
  frequent<-which(count>=n/4&active)
  by_col<-split(seq_along(j),factor(j,levels=seq_len(p)))
  for(col in frequent) {
   z<-rep(-mean[col]/spread[col],n);at<-by_col[[col]]
   z[i[at]]<-(value[at]-mean[col])/spread[col]
   dense_extra[[length(dense_extra)+1L]]<-z
  }
  keep<-active[j]&!j%in%frequent
  sparse_cols<-which(active&!seq_len(p)%in%frequent)
  value<-value[keep]/spread[j[keep]];i<-i[keep];j<-match(j[keep],sparse_cols);p<-length(sparse_cols)
 }
 if(length(dense_extra))dense<-cbind(dense,do.call(cbind,dense_extra))
 if(any(!is.finite(dense))||any(!is.finite(value)))stop('Mixed feature scaling overflow.')
 structure(list(dense=dense,i=as.integer(i),j=as.integer(j),x=value,n=n,p=p,
  by_row=split(seq_along(i),factor(i,levels=seq_len(n))),
  norm=la_index_sum(value^2,i,n),metric=metric,
  geometry='Exact numeric/count Euclidean coordinates; sparse column centering cancels in distances'),class='la_mixed_features')
}
la_build_mixed_features <- function(x,features,window,mixed_metric) {
 n<-nrow(x$subjects);ids<-x$subjects$id;numeric<-x
 keep<-x$dictionary$kind!='categorical';numeric$dictionary<-x$dictionary[keep,,drop=FALSE]
 numeric$measurements<-x$measurements[x$measurements$variable%in%numeric$dictionary$variable,,drop=FALSE]
 dense<-la_numeric_features_indexed(numeric,features,window)
 extra<-list();ii<-jj<-list();offset<-0L
 append_counts<-function(i,j,p,hellinger=FALSE,weight=1) {
  z<-la_count_coordinates(i,j,n,p)
  if(hellinger&&length(z$x)) {
   total<-la_index_sum(z$x,z$i,n)
   z$x<-sqrt(z$x/total[z$i])*weight
  }
  ii[[length(ii)+1L]]<<-z$i;jj[[length(jj)+1L]]<<-z$j+offset
  # Store aggregated values alongside indices; no repeated level/unit scans.
  values[[length(values)+1L]]<<-z$x;offset<<-offset+p
 }
 values<-list()
 owner<-match(x$episodes$id[match(x$measurements$episode_id,x$episodes$episode_id)],ids)
 for(v in x$dictionary$variable[!keep]) {
  at<-which(x$measurements$variable==v);m<-x$measurements[at,,drop=FALSE];who<-owner[at]
  extra[[length(extra)+1L]]<-tabulate(who,nbins=n)
  extra[[length(extra)+1L]]<-tabulate(who[m$status!='observed'],nbins=n)
  obs<-m$status=='observed';levels<-sort(unique(m$label[obs]))
  append_counts(who[obs],match(m$label[obs],levels),length(levels),mixed_metric=='hellinger')
 }
 e<-x$events;who<-match(x$episodes$id[match(e$episode_id,x$episodes$episode_id)],ids)
 levels<-sort(unique(e$event));label<-match(e$event,levels);p<-length(levels)
 if(mixed_metric=='standardized_counts') {
  # Preserve the old level-total/window count geometry, up to column order.
  append_counts(who,label,p)
  if(features=='temporal') {
   cuts<-seq(window[1],window[2],length.out=5)
   for(j in 1:4) {at<-e$time>=cuts[j]&e$time<cuts[j+1];append_counts(who[at],label[at],p)}
  }
 }else {
  # Total recording intensity stays explicit; histogram shape is normalized.
  extra[[length(extra)+1L]]<-tabulate(who,nbins=n)
  append_counts(who,label,p,TRUE,if(features=='temporal')1/sqrt(2)else 1)
  if(features=='temporal') {
   cuts<-seq(window[1],window[2],length.out=5);bin<-findInterval(e$time,cuts)
   at<-bin>=1&bin<=4&e$time<cuts[5]
   append_counts(who[at],(bin[at]-1L)*p+label[at],4L*p,TRUE,1/sqrt(2))
  }
 }
 if(length(extra)) {
  z<-do.call(cbind,extra);spread<-apply(z,2,stats::sd);spread[!is.finite(spread)|spread==0]<-1
  z<-sweep(sweep(z,2,colMeans(z),'-'),2,spread,'/');dense<-cbind(dense,z)
 }
 # The existing numeric representation was standardized twice; the second
 # pass is algebraically inert, but retain it for its floating-point convention.
 spread<-apply(dense,2,stats::sd);spread[!is.finite(spread)|spread==0]<-1
 dense<-sweep(sweep(dense,2,colMeans(dense),'-'),2,spread,'/')
 co<-list(i=as.integer(unlist(ii,use.names=FALSE)),j=as.integer(unlist(jj,use.names=FALSE)),
  x=as.numeric(unlist(values,use.names=FALSE)),p=offset)
 la_pack_features(dense,co,mixed_metric)
}
la_mixed_center <- function(f,ids) {
 at<-unlist(f$by_row[ids],use.names=FALSE)
 sparse<-la_index_sum(f$x[at],f$j[at],f$p)/length(ids)
 list(dense=colMeans(f$dense[ids,,drop=FALSE]),sparse=sparse)
}
la_mixed_distances <- function(f,ids,center) {
 dense<-rowSums(sweep(f$dense[ids,,drop=FALSE],2,center$dense,'-')^2)
 if(!f$p)return(dense)
 at<-unlist(f$by_row[ids],use.names=FALSE)
 dot<-la_index_sum(f$x[at]*center$sparse[f$j[at]],f$i[at],f$n)[ids]
 # Sparse columns have at least 75% zeros in count geometry, preventing
 # cancellation from huge nearly-constant uncentered counts. Hellinger values
 # are bounded. Dense frequent columns above were centered explicitly.
 q<-f$norm[ids]+sum(center$sparse^2)-2*dot
 tolerance<-64*.Machine$double.eps*pmax(1,f$norm[ids]+sum(center$sparse^2))
 if(any(q< -tolerance))stop('Sparse squared-distance cancellation exceeds tolerance.')
 dense+pmax(0,q)
}
la_mixed_curve_groups <- function(f,ids,k) {
 left<-ids;groups<-list()
 while(length(left)>=2*k) {
  center<-la_mixed_center(f,left);anchor<-left[which.max(la_mixed_distances(f,left,center))]
  near<-order(la_mixed_distances(f,left,la_mixed_center(f,anchor)))
  chosen<-left[near[seq_len(k)]];groups[[length(groups)+1L]]<-chosen;left<-setdiff(left,chosen)
 }
 c(groups,list(left))
}
la_capacity_groups <- function(f,ids,sensitive,k,confidence) {
 # Uniform fixed-size partition feasibility: N=G*k, cap=floor(C*k), and
 # each category count <= G*cap. At each step lower quotas preserve that
 # residual condition. Nearest admissible filling needs no pairwise matrix.
 if(length(ids)%%k)return(NULL)
 cap<-floor(confidence*k);G<-length(ids)/k
 levels<-sort(unique(sensitive));code<-match(sensitive,levels)
 lookup<-integer(f$n);lookup[ids]<-code
 counts<-tabulate(code,nbins=length(levels))
 if(cap<1||any(counts>G*cap))return(NULL)
 left<-ids;groups<-list()
 while(length(left)) {
  counts<-tabulate(lookup[left],nbins=length(levels));lower<-pmax(0,counts-(G-1)*cap)
  d<-la_mixed_distances(f,left,la_mixed_center(f,left))
  allowed<-if(sum(lower)==k)lower[lookup[left]]>0 else rep(TRUE,length(left))
  d[!allowed]<- -Inf;anchor<-left[which.max(d)]
  near<-left[order(la_mixed_distances(f,left,la_mixed_center(f,anchor)))]
  chosen<-anchor;used<-integer(length(levels));used[lookup[anchor]]<-1L
  for(j in which(lower>0)) {
   need<-max(0,lower[j]-used[j])
   if(need) {
    available<-near[lookup[near]==j&!near%in%chosen]
    if(length(available)<need)stop('Fixed-capacity lower-quota invariant failed.')
    chosen<-c(chosen,utils::head(available,need));used[j]<-used[j]+need
   }
  }
  for(i in near) {
   if(length(chosen)==k)break
   j<-lookup[i]
   if(!i%in%chosen&&used[j]<cap){chosen<-c(chosen,i);used[j]<-used[j]+1L}
  }
  if(length(chosen)!=k||any(used>cap)||any(used<lower))stop('Fixed-capacity allocation invariant failed.')
  groups[[length(groups)+1L]]<-chosen;left<-setdiff(left,chosen);G<-G-1L
 }
 groups
}
la_mixed_dense <- function(f,ids,max_dense_bytes=256*1024^2) {
 needed<-8*length(ids)*(ncol(f$dense)+f$p)
 scalar(max_dense_bytes,'max_dense_bytes')
 if(!is.finite(needed)||needed>max_dense_bytes)stop('Actual MDAV needs a dense feature table of at least ',
  format(ceiling(needed/1024^2)),' MiB (before backend copies), exceeding max_dense_bytes. Use method="farthest" for indexed grouping, or explicitly raise the dense budget.')
 sparse<-matrix(0,length(ids),f$p);at<-unlist(f$by_row[ids],use.names=FALSE)
 if(length(at))sparse[cbind(match(f$i[at],ids),f$j[at])]<-f$x[at]
 # A translation does not change Euclidean grouping; centering improves the
 # numerical conditioning of external backends without changing coordinates.
 if(f$p)sparse<-sweep(sparse,2,colMeans(sparse),'-')
 cbind(f$dense[ids,,drop=FALSE],sparse)
}
