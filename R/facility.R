# Assignment 4: Facility Layout and Facility Location.
# Calculation functions are independent of the Shiny interface.
fac_csv <- function(txt) {
  if (!nzchar(trimws(txt))) stop("Enter CSV data.")
  read.csv(text=txt,check.names=FALSE,stringsAsFactors=FALSE,na.strings=c("","NA"))
}
fac_numeric <- function(x,label,nonnegative=FALSE) {
  z <- suppressWarnings(as.numeric(x))
  if (!length(z) || any(!is.finite(z)) || (nonnegative && any(z<0)))
    stop(paste(label,if(nonnegative)"must be finite and non-negative." else "must be finite numbers."))
  z
}
fac_names <- function(x,label) {
  z <- trimws(as.character(x))
  if (!length(z)||anyNA(z)||any(!nzchar(z))||anyDuplicated(z))
    stop(paste(label,"must be nonempty and unique."))
  z
}
fac_matrix <- function(df, label, forbidden=FALSE, nonnegative=TRUE, blank=c("error","diagonal","zero")) {
  blank <- match.arg(blank)
  if(ncol(df)<2||!nrow(df)||nrow(df)>50||ncol(df)>51)
    stop(paste(label,"requires a row-name column and 1 to 50 data rows/columns."))
  rn <- fac_names(df[[1]],"Row labels")
  cn <- fac_names(names(df)[-1],"Column labels")
  raw <- as.matrix(df[-1]); bad <- matrix(FALSE,nrow(raw),ncol(raw))
  if(blank!="error"){
    txt <- trimws(as.character(raw)); empty <- is.na(txt) | txt %in% c("","-","\u2014","\u2013")
    if(blank=="diagonal") empty <- empty & as.vector(outer(rn,cn,"=="))
    raw[empty] <- 0
  }
  if(forbidden)bad <- matrix(toupper(trimws(raw))=="M",nrow(raw),ncol(raw))
  if(anyNA(bad))stop(paste(label,"contains missing values."))
  z <- matrix(0,nrow(raw),ncol(raw),dimnames=list(rn,cn))
  if(any(!bad))z[!bad] <- fac_numeric(raw[!bad],label,nonnegative)
  z[bad] <- Inf
  z
}
fac_align_square <- function(x,names_expected,label) {
  if(!setequal(rownames(x),names_expected)||!setequal(colnames(x),names_expected))
    stop(paste(label,"must have the same row and column department labels."))
  x[names_expected,names_expected,drop=FALSE]
}
fac_table <- function(x, first="Department") {
  df <- data.frame(rownames(x),as.data.frame(x,check.names=FALSE),check.names=FALSE)
  names(df)[1] <- first
  df
}
fac_from_to <- function(trips,distances,rate) {
  rate <- fac_numeric(rate,"Cost per unit distance",TRUE)
  if(length(rate)!=1)stop("Enter one cost rate.")
  if(!setequal(rownames(trips),colnames(trips)))stop("Trip matrix must be square with matching labels.")
  ids <- rownames(trips)
  trips <- fac_align_square(trips,ids,"Trips")
  distances <- fac_align_square(distances,ids,"Distances")
  cost <- trips*distances*rate
  totals <- rbind(cbind(cost,Row_total=rowSums(cost)),Column_total=c(colSums(cost),sum(cost)))
  largest <- which(cost==max(cost),arr.ind=TRUE)
  cells <- data.frame(From=ids[largest[,1]],To=ids[largest[,2]],Cost=cost[largest])
  list(cost=cost,totals=totals,largest=cells,total=sum(cost))
}
# Hungarian shortest augmenting path implementation (square cost matrix).
# A finite dominating penalty represents M. Reject an assignment using M.
fac_hungarian <- function(cost) {
  nr<-nrow(cost);nc<-ncol(cost)
  if(nr>nc)stop("There must be at least as many locations as machines.")
  if(any(rowSums(is.finite(cost))==0))stop("A machine has no allowed location.")
  finite <- cost[is.finite(cost)]
  if(!length(finite))stop("No allowed assignments.")
  # Normalize finite entries to [0,1] so a penalty of n+1 dominates.
  mn<-min(finite);spread<-max(finite)-mn
  if(!is.finite(spread))stop("Cost range is too large.")
  a<-matrix(0,nc,nc);a[seq_len(nr),]<-ifelse(is.finite(cost),(cost-mn)/max(spread,1),nc+1)
  u<-numeric(nc);v<-numeric(nc+1L);p<-integer(nc+1L);way<-integer(nc+1L)
  for(i in seq_len(nc)){
    p[1]<-i;j0<-1L;minv<-rep(Inf,nc+1L);used<-rep(FALSE,nc+1L)
    repeat{
      used[j0]<-TRUE;i0<-p[j0];delta<-Inf;j1<-0L
      for(j in seq.int(2L,nc+1L))if(!used[j]){
        cur<-a[i0,j-1L]-u[i0]-v[j]
        if(cur<minv[j]){minv[j]<-cur;way[j]<-j0}
        if(minv[j]<delta){delta<-minv[j];j1<-j}
      }
      for(j in seq_len(nc+1L)){
        if(used[j]){u[p[j]]<-u[p[j]]+delta;v[j]<-v[j]-delta}
        else minv[j]<-minv[j]-delta
      }
      j0<-j1
      if(p[j0]==0L)break
    }
    repeat{
      j1<-way[j0];p[j0]<-p[j1];j0<-j1
      if(j0==1L)break
    }
  }
  assigned<-integer(nc)
  assigned[p[-1]]<-seq_len(nc)
  actual<-cost[cbind(seq_len(nr),assigned[seq_len(nr)])]
  if(any(!is.finite(actual)))stop("No feasible assignment avoids all forbidden machine-location pairs.")
  machines<-c(rownames(cost),if(nc>nr)paste("Dummy",seq_len(nc-nr)))
  data.frame(Machine=machines,Location=colnames(cost)[assigned],
             Cost=c(actual,rep(0,nc-nr)),Dummy=seq_len(nc)>nr)
}
fac_points <- function(df,weights=FALSE) {
  if(ncol(df)<(if(weights)4 else 3))stop("Enter name, x, y and (where required) load.")
  p<-data.frame(Name=fac_names(df[[1]],"Point labels"),X=fac_numeric(df[[2]],"X"),
                Y=fac_numeric(df[[3]],"Y"))
  if(weights){
    p$Load<-fac_numeric(df[[4]],"Load",TRUE)
    if(sum(p$Load)<=0||!is.finite(sum(p$Load)))stop("Total load must be positive and finite.")
  }
  p
}
fac_distance <- function(x,y,metric="rectilinear") {
  dx<-outer(x,x,"-");dy<-outer(y,y,"-")
  if(metric=="rectilinear")abs(dx)+abs(dy) else sqrt(dx^2+dy^2)
}
fac_craft <- function(points,flow,max_iter=200) {
  n<-nrow(points);ids<-points$Name
  if(n<2||n>20)stop("CRAFT supports 2 to 20 departments.")
  flow<-fac_align_square(flow,ids,"Flow")
  xy<-as.matrix(points[c("X","Y")]);orig<-xy
  cost<-function(z)sum(flow*fac_distance(z[,1],z[,2]))
  current<-cost(xy);initial<-current
  pairs<-t(combn(seq_len(n),2))
  history<-list();progress<-data.frame(Iteration=0,Cost=current);converged<-FALSE
  for(k in seq_len(max_iter)){
    values<-apply(pairs,1,function(pair){
      candidate<-xy;candidate[pair,]<-candidate[rev(pair),,drop=FALSE];cost(candidate)
    })
    best<-which.min(values)
    improvement<-current-values[best]
    chosen<-rep(FALSE,nrow(pairs))
    if(improvement>1e-9*max(1,abs(current)))chosen[best]<-TRUE
    history[[k]]<-data.frame(Iteration=k,Department_1=ids[pairs[,1]],
      Department_2=ids[pairs[,2]],Current_cost=current,Candidate_cost=values,
      Improvement=current-values,Selected=chosen)
    if(!any(chosen)){converged<-TRUE;break}
    pair<-pairs[best,];xy[pair,]<-xy[rev(pair),,drop=FALSE];current<-values[best]
    progress<-rbind(progress,data.frame(Iteration=k,Cost=current))
  }
  list(initial=initial,final=current,converged=converged,history=do.call(rbind,history),
       progress=progress,positions=data.frame(Name=ids,Original_X=orig[,1],Original_Y=orig[,2],
                      Final_X=xy[,1],Final_Y=xy[,2]))
}
fac_rating <- function(df) {
  if(ncol(df)<3||!nrow(df))stop("Enter factor, weight, and at least one candidate site.")
  ids<-fac_names(df[[1]],"Factors");sites<-fac_names(names(df)[-(1:2)],"Sites")
  w<-fac_numeric(df[[2]],"Weights",TRUE)
  if(sum(w)<=0||!is.finite(sum(w)))stop("Weight sum must be positive and finite.")
  scores<-matrix(fac_numeric(as.matrix(df[-(1:2)]),"Scores",TRUE),nrow=nrow(df),
                 dimnames=list(ids,sites))
  w<-w/sum(w);weighted<-scores*w
  totals<-colSums(weighted)
  ranking<-data.frame(Site=sites,Weighted_score=totals,Rank=rank(-totals,ties.method="min"))
  ranking<-ranking[order(ranking$Rank),,drop=FALSE];rownames(ranking)<-NULL
  list(ranking=ranking,weighted=cbind(data.frame(Factor=ids,Normalized_weight=w),
                                     as.data.frame(weighted,check.names=FALSE)))
}
fac_break_even <- function(df,volume) {
  if(ncol(df)<3||!nrow(df)||nrow(df)>30)stop("Enter 1 to 30 sites with fixed and variable costs.")
  sites<-fac_names(df[[1]],"Sites");fixed<-fac_numeric(df[[2]],"Fixed costs",TRUE)
  variable<-fac_numeric(df[[3]],"Variable costs",TRUE)
  volume<-fac_numeric(volume,"Volume",TRUE)
  if(length(volume)!=1)stop("Enter one volume.")
  cross<-data.frame(Site_1=character(),Site_2=character(),Volume=numeric(),Note=character())
  if(length(sites)>1)for(i in seq_len(length(sites)-1))for(j in seq.int(i+1,length(sites))){
    same<-abs(variable[i]-variable[j])<=1e-12
    q<-if(same)NA_real_ else (fixed[j]-fixed[i])/(variable[i]-variable[j])
    note<-if(same)if(fixed[i]==fixed[j])"Identical cost lines" else "Parallel cost lines" else
      if(q<0)"Outside non-negative volume" else "Crossover"
    cross<-rbind(cross,data.frame(Site_1=sites[i],Site_2=sites[j],Volume=q,Note=note))
  }
  breaks<-sort(unique(c(0,cross$Volume[is.finite(cross$Volume)&cross$Volume>0])))
  ends<-c(breaks[-1],Inf)
  best_at<-function(q){z<-fixed+q*variable;paste(sites[abs(z-min(z))<=1e-8*max(1,abs(min(z)))],collapse=", ")}
  intervals<-data.frame(From=breaks,To=ends,Cheapest= vapply(seq_along(breaks),function(i){
    q<-if(is.finite(ends[i]))breaks[i]+(ends[i]-breaks[i])/2 else breaks[i]+max(1,breaks[i]*.1)
    best_at(q)
  },character(1)),Best_at_start=vapply(breaks,best_at,character(1)))
  z<-fixed+variable*volume
  list(sites=sites,fixed=fixed,variable=variable,cross=cross,intervals=intervals,
       volume=volume,at_volume=data.frame(Site=sites,Fixed=fixed,Variable=variable,Total_cost=z),
       best=best_at(volume),plot_max=max(1,volume,breaks)*1.1)
}
fac_gravity <- function(p) c(X=weighted.mean(p$X,p$Load),Y=weighted.mean(p$Y,p$Load))
fac_ld <- function(p,x,y,metric) {
  dx<-p$X-x;dy<-p$Y-y
  sum(p$Load*(if(metric=="rectilinear")abs(dx)+abs(dy)else sqrt(dx^2+dy^2)))
}
fac_load_distance <- function(p,candidates,metric) {
  score<-vapply(seq_len(nrow(candidates)),function(i)fac_ld(p,candidates$X[i],candidates$Y[i],metric),numeric(1))
  cog<-fac_gravity(p)
  list(candidates=transform(candidates,Score=score,Rank=rank(score,ties.method="min")),
       gravity=data.frame(X=cog[1],Y=cog[2],Score=fac_ld(p,cog[1],cog[2],metric),row.names=NULL))
}
fac_weighted_median <- function(z,w) {
  i<-order(z);z<-z[i];w<-w[i];cum<-cumsum(w);half<-sum(w)/2
  j<-which(cum>=half)[1];upper<-z[j]
  if(abs(cum[j]-half)<=1e-10*max(1,half)&&j<length(z)){
    next_pos<-which(seq_along(z)>j&w>0)[1]
    if(!is.na(next_pos))upper<-z[next_pos]
  }
  list(value=z[j],upper=upper,table=data.frame(Coordinate=z,Weight=w,Cumulative_weight=cum,Half_total=half))
}
fac_minisum <- function(p) {
  x<-fac_weighted_median(p$X,p$Load);y<-fac_weighted_median(p$Y,p$Load)
  list(x=x,y=y,solution=data.frame(X=x$value,Y=y$value,X_optimal_upper=x$upper,
    Y_optimal_upper=y$upper,Total_distance=fac_ld(p,x$value,y$value,"rectilinear")))
}
# Modified Weiszfeld handles exact coincidences with a demand point.
fac_weiszfeld <- function(p,tol=1e-7,max_iter=1000) {
  if(length(tol)!=1||!is.finite(tol)||tol<=0)stop("Tolerance must be positive.")
  if(length(max_iter)!=1||!is.finite(max_iter)||max_iter<1||max_iter>5000||max_iter!=floor(max_iter))
    stop("Maximum iterations must be a whole number from 1 to 5000.")
  p<-p[p$Load>0,,drop=FALSE];xy<-as.matrix(p[c("X","Y")]);w<-p$Load
  z<-unname(fac_gravity(p));objective<-function(z)fac_ld(p,z[1],z[2],"euclidean")
  history<-data.frame(Iteration=0,X=z[1],Y=z[2],Objective=objective(z),Step=0)
  converged<-FALSE
  for(k in seq_len(max_iter)){
    dx<-sweep(xy,2,z,"-");dist<-sqrt(rowSums(dx^2));hit<-dist==0
    if(all(hit)){converged<-TRUE;break}
    a<-w[!hit]/dist[!hit]
    target<-colSums(xy[!hit,,drop=FALSE]*a)/sum(a)
    if(any(hit)){
      residual<-sqrt(sum(colSums(dx[!hit,,drop=FALSE]*a)^2))
      coincident<-sum(w[hit])
      if(residual<=coincident){converged<-TRUE;break}
      eta<-coincident/residual;target<-(1-eta)*target+eta*z
    }
    step<-sqrt(sum((target-z)^2));z<-target
    history<-rbind(history,data.frame(Iteration=k,X=z[1],Y=z[2],Objective=objective(z),Step=step))
    if(step<=tol){converged<-TRUE;break}
  }
  list(solution=data.frame(X=z[1],Y=z[2],Total_distance=objective(z),
             Iterations=tail(history$Iteration,1),Converged=converged),history=history)
}
fac_sample <- function(method) switch(method,
  from_to=list(a="Department,A,B,C\nA,0,20,10\nB,5,0,15\nC,4,10,0",b="Department,A,B,C\nA,0,4,8\nB,4,0,3\nC,8,3,0",la="Trips matrix (CSV)",lb="Distance matrix (CSV)"),
  assignment=list(a="Machine,L1,L2,L3\nM1,8,2,M\nM2,4,7,3",la="Machine-location cost matrix (CSV; M = forbidden)"),
  craft=list(a="Department,X,Y\nA,0,0\nB,8,0\nC,2,0",b="Department,A,B,C\nA,0,20,2\nB,5,0,2\nC,1,4,0",la="Department centroids (CSV)",lb="Flow matrix (CSV)"),
  rating=list(a="Factor,Weight,Site A,Site B,Site C\nLabor,0.4,80,90,70\nTransport,0.35,90,60,85\nUtilities,0.25,70,80,90",la="Factor, weight and site scores (CSV)"),
  breakeven=list(a="Site,Fixed,Variable\nA,1000,8\nB,3000,4\nC,5000,2",la="Site, fixed cost, variable cost (CSV)"),
  load_distance=list(a="Point,X,Y,Load\nA,0,0,10\nB,10,0,20\nC,5,8,15",b="Site,X,Y\nS1,4,3\nS2,7,3\nS3,6,5",la="Existing points and loads (CSV)",lb="Candidate sites (CSV)"),
  minisum=list(a="Point,X,Y,Load\nA,0,0,10\nB,10,0,20\nC,5,8,15",la="Existing points and loads (CSV)"),
  weiszfeld=list(a="Point,X,Y,Load\nA,0,0,10\nB,10,0,20\nC,5,8,15",la="Existing points and loads (CSV)"))
fac_plot_points <- function(p,sites=NULL,special=NULL) {
  x<-c(p$X,sites$X,special$X);y<-c(p$Y,sites$Y,special$Y)
  plot(p$X,p$Y,pch=16,col="steelblue",cex=1+2*sqrt(p$Load/max(p$Load)),asp=1,
       xlim=range(x)+c(-1,1),ylim=range(y)+c(-1,1),xlab="X",ylab="Y",main="Facility coordinates")
  text(p$X,p$Y,p$Name,pos=3)
  if(!is.null(sites)){points(sites$X,sites$Y,pch=17,col="darkorange",cex=1.3);text(sites$X,sites$Y,sites$Name,pos=1)}
  if(!is.null(special)){points(special$X,special$Y,pch=8,col="firebrick",cex=2);text(special$X,special$Y,"Solution",pos=4)}
}
facility_ui <- function(id,type) {
  ns<-shiny::NS(id)
  methods<-if(type=="layout")c("From-to chart"="from_to","Assignment (Hungarian)"="assignment","Pairwise exchange (CRAFT)"="craft") else
    c("Weighted factor rating"="rating","Break-even analysis"="breakeven",
      "Load-distance and centre of gravity"="load_distance","Rectilinear minisum"="minisum","Euclidean minisum (Weiszfeld)"="weiszfeld")
  shiny::sidebarLayout(shiny::sidebarPanel(
    shiny::selectInput(ns("method"),"Method",methods),
    shiny::uiOutput(ns("inputs")),
    shiny::actionButton(ns("calculate"),"Calculate",class="btn-primary"),
    shiny::helpText("Edit the example CSV data or upload CSV/Excel. Use the first worksheet in Excel. Recalculate after changing inputs.")
  ),shiny::mainPanel(shiny::uiOutput(ns("summary")),shiny::uiOutput(ns("tables")),shiny::plotOutput(ns("plot"),height="420px")))
}
facility_server <- function(id,type) {
  shiny::moduleServer(id,function(input,output,session){
    output$inputs<-shiny::renderUI({
      ns<-session$ns;m<-input$method;shiny::req(m)
      s<-fac_sample(m)
      shiny::tagList(
        shiny::fileInput(ns("upload_a"),"Upload first data table",accept=c(".csv",".xlsx",".xls")),
        shiny::textAreaInput(ns("a"),s$la,s$a,rows=8),
        if(!is.null(s$b))shiny::tagList(shiny::fileInput(ns("upload_b"),"Upload second data table",accept=c(".csv",".xlsx",".xls")),
          shiny::textAreaInput(ns("b"),s$lb,s$b,rows=8)),
        if(m=="from_to")shiny::numericInput(ns("rate"),"Cost per unit distance per trip",1,min=0),
        if(m=="breakeven")shiny::numericInput(ns("volume"),"Volume",1000,min=0),
        if(m=="load_distance")shiny::radioButtons(ns("metric"),"Distance metric",c("Rectilinear"="rectilinear","Euclidean"="euclidean")),
        if(m=="weiszfeld")shiny::tagList(shiny::numericInput(ns("tol"),"Convergence tolerance",1e-7,min=1e-12),
          shiny::numericInput(ns("max_iter"),"Maximum iterations",1000,min=1,max=5000))
      )
    })
    for(pair in list(c("upload_a","a"),c("upload_b","b")))local({
      src<-pair[1];dst<-pair[2]
      shiny::observeEvent(input[[src]],{
        tryCatch({
          f<-input[[src]];ext<-tolower(tools::file_ext(f$name))
          df<-if(ext=="csv")read_csv_file(f$datapath)else if(ext%in%c("xls","xlsx"))read_excel_file(f$datapath)else stop("Upload CSV or Excel.")
          shiny::updateTextAreaInput(session,dst,value=paste(capture.output(write.csv(df,row.names=FALSE)),collapse="\n"))
        },error=function(e)shiny::showNotification(conditionMessage(e),type="error"))
      },ignoreInit=TRUE)
    })
    result<-shiny::eventReactive(input$calculate,{
      tryCatch({
        m<-input$method;a<-fac_csv(input$a)
        if(m=="from_to"){
          r<-fac_from_to(fac_matrix(a,"Trips",blank="zero"),fac_matrix(fac_csv(input$b),"Distances",blank="diagonal"),input$rate)
          # The largest cost cells are labeled on the plot and listed separately.
          plotter<-function(){
            z<-r$cost;nr<-nrow(z);nc<-ncol(z)
            image(seq_len(nc),seq_len(nr),t(z[nr:1,,drop=FALSE]),axes=FALSE,xlab="To",ylab="From",
                  col=hcl.colors(20,"YlOrRd",rev=TRUE),main="From-to cost matrix")
            axis(1,at=seq_len(nc),labels=colnames(z));axis(2,at=seq_len(nr),labels=rev(rownames(z)),las=1)
            for(i in seq_len(nr))for(j in seq_len(nc))text(j,nr-i+1,format(round(z[i,j],2)),font=if(z[i,j]==max(z))2 else 1)
            for(k in seq_len(nrow(r$largest))){i<-match(r$largest$From[k],rownames(z));j<-match(r$largest$To[k],colnames(z));rect(j-.49,nr-i+.51,j+.49,nr-i+1.49,border="red",lwd=2)}
          }
          return(list(ok=TRUE,message=sprintf("Total handling cost: %.2f",r$total),tables=list("Cost matrix and totals"=fac_table(r$totals),"Largest cells"=r$largest),plot=plotter))
        }
        if(m=="assignment"){
          z<-fac_matrix(a,"Assignment costs",forbidden=TRUE,nonnegative=FALSE);r<-fac_hungarian(z)
          return(list(ok=TRUE,message=sprintf("Optimal assignment cost: %.2f",sum(r$Cost)),
             tables=list("Optimal assignment"=r),plot=function(){barplot(r$Cost,names.arg=r$Machine,col=ifelse(r$Dummy,"grey","steelblue"),ylab="Cost",main="Assigned costs");abline(h=0)}))
        }
        if(m=="craft"){
          r<-fac_craft(fac_points(a),fac_matrix(fac_csv(input$b),"Flow",blank="zero"))
          return(list(ok=TRUE,message=sprintf("Initial cost %.2f; final cost %.2f. %s",r$initial,r$final,
               if(r$converged)"No improving pairwise exchange remains."else"Iteration limit reached."),
               tables=list("Department centroids"=r$positions,"Accepted exchange costs"=r$progress,"Every candidate exchange"=r$history),
               plot=function(){z<-r$positions;plot(z$Original_X,z$Original_Y,pch=1,asp=1,xlim=range(c(z$Original_X,z$Final_X))+c(-1,1),ylim=range(c(z$Original_Y,z$Final_Y))+c(-1,1),xlab="X",ylab="Y",main="Original and final centroids");points(z$Final_X,z$Final_Y,pch=16,col="steelblue");text(z$Original_X,z$Original_Y,z$Name,pos=3,col="grey40");text(z$Final_X,z$Final_Y,z$Name,pos=1,col="steelblue");legend("topright",c("Original","Final"),pch=c(1,16),col=c("black","steelblue"),bty="n")}))
        }
        if(m=="rating"){
          r<-fac_rating(a)
          return(list(ok=TRUE,message=paste("Highest rated site(s):",paste(r$ranking$Site[r$ranking$Rank==1],collapse=", ")),tables=list("Ranking"=r$ranking,"Weighted factor scores"=r$weighted),
            plot=function()barplot(r$ranking$Weighted_score,names.arg=r$ranking$Site,col="steelblue",ylab="Weighted score",main="Site ranking")))
        }
        if(m=="breakeven"){
          r<-fac_break_even(a,input$volume)
          return(list(ok=TRUE,message=sprintf("Cheapest at volume %.2f: %s",r$volume,r$best),
             tables=list("Costs at selected volume"=r$at_volume,"Pairwise crossover volumes"=r$cross,"Cheapest volume ranges"=r$intervals),
             plot=function(){q<-seq(0,r$plot_max,length.out=200);z<-outer(q,r$variable)+matrix(r$fixed,nrow=length(q),ncol=length(r$fixed),byrow=TRUE)
               cols<-seq_along(r$sites);matplot(q,z,type="l",lty=1,col=cols,lwd=2,xlab="Volume",ylab="Total cost",main="Break-even analysis");abline(v=r$volume,lty=2);legend("topleft",r$sites,col=cols,lty=1,bty="n")}))
        }
        p<-fac_points(a,TRUE)
        if(m=="load_distance"){
          sites<-fac_points(fac_csv(input$b));r<-fac_load_distance(p,sites,input$metric)
          return(list(ok=TRUE,message=paste("Best candidate(s):",paste(r$candidates$Name[r$candidates$Rank==1],collapse=", ")),
             tables=list("Candidate scores"=r$candidates,"Centre of gravity"=r$gravity),plot=function()fac_plot_points(p,sites,r$gravity)))
        }
        if(m=="minisum"){
          r<-fac_minisum(p)
          return(list(ok=TRUE,message=sprintf("Minimum rectilinear load-distance: %.4f",r$solution$Total_distance),
             tables=list("Solution (optimal coordinate intervals)"=r$solution,"Sorted X coordinates"=r$x$table,"Sorted Y coordinates"=r$y$table),
             plot=function()fac_plot_points(p,special=r$solution)))
        }
        if(m=="weiszfeld"){
          r<-fac_weiszfeld(p,input$tol,input$max_iter)
          return(list(ok=TRUE,message=if(r$solution$Converged)"Weiszfeld converged from the centre of gravity."else"Iteration limit reached; result is an approximation.",
             tables=list("Euclidean solution"=r$solution,"Iteration history"=r$history),plot=function()fac_plot_points(p,special=r$solution)))
        }
        stop("Unknown method.")
      },error=function(e)list(ok=FALSE,message=conditionMessage(e)))
    },ignoreInit=TRUE)
    ready<-shiny::reactive({r<-result();shiny::req(r$ok);r})
    output$summary<-shiny::renderUI({
      if(input$calculate==0)return(shiny::helpText("Enter data and click Calculate."))
      r<-result();shiny::div(class=if(r$ok)"alert alert-info"else"alert alert-warning",r$message)
    })
    output$tables<-shiny::renderUI({
      r<-ready();ns<-session$ns
      shiny::tagList(lapply(seq_along(r$tables),function(i)shiny::tagList(shiny::h4(names(r$tables)[i]),
        shiny::div(style="overflow-x:auto;",shiny::tableOutput(ns(paste0("t",i)))))))
    })
    for(i in seq_len(3))local({j<-i;output[[paste0("t",j)]]<-shiny::renderTable({
      r<-ready();shiny::req(length(r$tables)>=j);r$tables[[j]]
    },digits=4,na="-")})
    output$plot<-shiny::renderPlot({r<-ready();r$plot()})
  })
}
