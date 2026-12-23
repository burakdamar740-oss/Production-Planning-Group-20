# Assignment 3: Aggregate Planning. All quantities are in aggregate units.
# Costs: hiring/firing per worker; regular, overtime, idle and subcontract
# per unit of capacity/output; holding per unit of ending inventory per period.
ap_tol <- 1e-7
ap_num <- function(x, name, positive = FALSE) {
  if (!is.numeric(x) || length(x) == 0 || any(!is.finite(x)) ||
      any(x < 0) || (positive && any(x <= 0)))
    stop(paste(name, if (positive) "must be positive." else "must be non-negative."))
  x
}
ap_scalar <- function(x, name, positive = FALSE) {
  if (length(x) != 1L) stop(paste(name, "must be a single value."))
  ap_num(x, name, positive)
}
ap_data <- function(df) {
  if (!is.data.frame(df) || ncol(df) < 3 || nrow(df) < 1 || nrow(df) > 36)
    stop("Enter 1 to 36 periods with columns: Period, Demand, Working_days.")
  p <- trimws(as.character(df[[1]]))
  if (anyNA(p) || any(!nzchar(p)) || anyDuplicated(p))
    stop("Period names must be nonempty and unique.")
  d <- suppressWarnings(as.numeric(df[[2]]))
  days <- suppressWarnings(as.numeric(df[[3]]))
  data.frame(Period = p, Demand = ap_num(d, "Demand"),
             Working_days = ap_num(days, "Working days", TRUE))
}
ap_settings <- function(K, w0, i0, target, costs, ot_ratio = 0, sub_cap = 0) {
  for (nm in c("hire","fire","regular","overtime","idle","subcontract","holding"))
    ap_scalar(costs[[nm]], nm)
  list(K = ap_scalar(K, "Productivity", TRUE), w0 = ap_scalar(w0, "Starting workforce"),
       i0 = ap_scalar(i0, "Starting inventory"), target = ap_scalar(target, "Ending inventory"),
       costs = costs, ot_ratio = ap_scalar(ot_ratio, "Overtime capacity ratio"),
       sub_cap = ap_scalar(sub_cap, "Subcontract capacity"))
}
ap_plan <- function(d, s, w, regular, overtime = rep(0, nrow(d)),
                    subcontract = rep(0, nrow(d))) {
  cap <- w * d$Working_days * s$K
  delta <- diff(c(s$w0, w)); delta[abs(delta)<ap_tol] <- 0
  inv <- s$i0 + cumsum(regular + overtime + subcontract - d$Demand)
  inv[abs(inv) < ap_tol] <- 0
  idle <- pmax(cap - regular, 0)
  cst <- s$costs
  z <- data.frame(Period = d$Period, Demand = d$Demand, Working_days = d$Working_days,
      Workers = w, Hired = pmax(delta,0), Fired = pmax(-delta,0)+0,
      Regular = regular, Overtime = overtime, Subcontract = subcontract,
      Production = regular + overtime + subcontract, Idle_capacity = idle,
      Inventory = inv, Hiring_cost = pmax(delta,0)*cst$hire,
      Firing_cost = pmax(-delta,0)*cst$fire, Regular_cost = regular*cst$regular,
      Overtime_cost = overtime*cst$overtime, Subcontract_cost = subcontract*cst$subcontract,
      Idle_cost = idle*cst$idle, Holding_cost = pmax(inv,0)*cst$holding)
  cost_names <- grep("_cost$", names(z), value = TRUE)
  z$Total_cost <- rowSums(z[cost_names])
  costs <- colSums(z[cost_names])
  costs <- c(costs, Total_cost = sum(z$Total_cost))
  notes <- character()
  if (any(inv < -ap_tol)) notes <- c(notes, "Negative inventory: demand is not met on time. This plan is infeasible without backorders; no shortage cost is included.")
  if (abs(tail(inv,1)-s$target)>ap_tol) notes <- c(notes, sprintf("Ending inventory %.2f differs from target %.2f.", tail(inv,1), s$target))
  if (any(regular > cap+ap_tol) || any(overtime > cap*s$ot_ratio+ap_tol) ||
      any(subcontract > s$sub_cap+ap_tol)) notes <- c(notes, "Production capacity exceeded.")
  list(table = z, costs = costs, notes = notes)
}
ap_heuristic <- function(d, s, method, changes = integer()) {
  n <- nrow(d); kday <- s$K*d$Working_days
  starts <- switch(method, chase = seq_len(n), level = 1L,
                   mixed = sort(unique(c(1L, changes))),
                   stop("Unknown heuristic."))
  if (anyNA(starts) || any(starts < 1 | starts > n | starts != floor(starts)))
    stop("Workforce change periods are invalid.")
  ends <- c(starts[-1]-1L,n)
  w <- rw <- numeric(n); inv <- inv_r <- s$i0
  for (i in seq_along(starts)) {
    idx <- seq.int(starts[i],ends[i])
    goal <- if (ends[i]==n) s$target else 0
    need <- cumsum(d$Demand[idx]) + c(rep(0,length(idx)-1L),goal)
    cap  <- cumsum(kday[idx])
    w[idx]  <- max(0,(need-inv)/cap)
    rw[idx] <- ceiling(max(0,(need-inv_r)/cap)-ap_tol)
    inv   <- inv   + sum(w[idx]*kday[idx]-d$Demand[idx])
    inv_r <- inv_r + sum(rw[idx]*kday[idx]-d$Demand[idx])
  }
  list(original = ap_plan(d,s,w,w*kday),
       rounded = ap_plan(d,s,rw,rw*kday),
       note = "Chase: workforce changes every period. Level: one workforce. Mixed: one workforce per selected block. Rounded heuristic uses full regular capacity.")
}
ap_lp_solve <- function(objective, mat, dir, rhs) {
  if (!requireNamespace("lpSolve", quietly = TRUE))
    stop("Install lpSolve first: install.packages('lpSolve').")
  res <- lpSolve::lp("min",objective,mat,dir,rhs)
  if (res$status != 0) stop(paste("No optimal feasible solution. Solver status:",res$status))
  pmax(res$solution,0)
}
ap_lp <- function(d, s, allow_idle = TRUE) {
  n <- nrow(d); kday <- d$Working_days*s$K
  v <- matrix(seq_len(8*n),nrow=n,dimnames=list(NULL,c("W","H","F","R","O","S","I","U")))
  objective <- numeric(8*n)
  map <- c(H="hire",F="fire",R="regular",O="overtime",S="subcontract",I="holding",U="idle")
  for (j in names(map)) objective[v[,j]] <- s$costs[[map[[j]]]]
  rows <- list(); dirs <- character(); rhs <- numeric()
  add <- function(idx, coef, direction, bound) {
    row <- numeric(8*n); row[idx] <- coef
    rows[[length(rows)+1L]] <<- row
    dirs <<- c(dirs,direction); rhs <<- c(rhs,bound)
  }
  for (t in seq_len(n)) {
    add(c(v[t,c("W","H","F")],if(t>1)v[t-1,"W"]),c(1,-1,1,if(t>1)-1),"=",if(t==1)s$w0 else 0)
    add(c(v[t,c("R","O","S","I")],if(t>1)v[t-1,"I"]),c(1,1,1,-1,if(t>1)1),"=",d$Demand[t]-if(t==1)s$i0 else 0)
    add(v[t,c("R","U","W")],c(1,1,-kday[t]),"=",0)
    add(v[t,c("O","W")],c(1,-s$ot_ratio*kday[t]),"<=",0)
    add(v[t,"S"],1,"<=",s$sub_cap)
    if (!allow_idle) add(v[t,"U"],1,"=",0)
  }
  add(v[n,"I"],1,"=",s$target)
  x <- ap_lp_solve(objective,do.call(rbind,rows),dirs,rhs)
  w <- x[v[,"W"]]; reg <- x[v[,"R"]]; ot <- x[v[,"O"]]; sub <- x[v[,"S"]]
  rw <- ceiling(pmax(w-ap_tol,0))
  rounded_reg <- if (allow_idle) reg else rw*kday
  list(original=ap_plan(d,s,w,reg,ot,sub),
       rounded=ap_plan(d,s,rw,rounded_reg,ot,sub),
       note=if (allow_idle) "LP minimizes cost without shortages and with the exact ending inventory target. Rounded plan keeps output fixed and adds idle capacity." else
         "LP minimizes cost without shortages and without idle capacity. Rounded plan keeps full capacity and may exceed the inventory target; this is flagged.")
}
# Transportation: each period supplies regular, overtime and subcontract units.
# Demand is due in each period; an extra column represents final inventory.
# Later production cannot fulfill earlier demand. Unused capacity is allowed.
ap_transport_model <- function(d,s,w) {
  n <- nrow(d); cap <- w*d$Working_days*s$K
  time <- c(1,rep(seq_len(n),each=3))
  type <- c("Initial",rep(c("Regular","Overtime","Subcontract"),n))
  supply <- c(s$i0,as.vector(rbind(cap,s$ot_ratio*cap,rep(s$sub_cap,n))))
  demand <- c(d$Demand,s$target)
  dest <- seq_len(n+1)
  names_row <- c("Initial inventory",paste(rep(d$Period,each=3),type[-1],sep=" / "))
  names_col <- c(d$Period,"Ending inventory")
  allowed <- outer(time,dest,function(a,b) a<=b)
  unit <- c(0,rep(c(s$costs$regular-s$costs$idle,s$costs$overtime,s$costs$subcontract),n))
  cost <- outer(time,dest,function(a,b) (b-a)*s$costs$holding)+unit
  dimnames(cost) <- list(names_row,names_col)
  list(supply=supply,demand=demand,allowed=allowed,cost=cost,cap=cap,n=n)
}
ap_transport_greedy <- function(m,method) {
  x <- matrix(0,nrow(m$cost),ncol(m$cost),dimnames=dimnames(m$cost))
  supply <- m$supply; demand <- m$demand
  allocate <- function(i,j) {
    q <- min(supply[i],demand[j])
    x[i,j] <<- x[i,j]+q; supply[i] <<- supply[i]-q; demand[j] <<- demand[j]-q
  }
  # Initial inventory is mandatory; reserve it for earliest demands first.
  for(j in seq_along(demand)) if(supply[1]>ap_tol) allocate(1,j)
  repeat {
    eligible <- m$allowed & outer(supply>ap_tol,demand>ap_tol,"&")
    eligible[1,] <- FALSE
    a <- which(eligible,arr.ind=TRUE)
    if(!nrow(a)) break
    pick <- if(method=="northwest") order(a[,1],a[,2])[1] else
      order(m$cost[a],a[,2],a[,1])[1]
    allocate(a[pick,1],a[pick,2])
  }
  list(x=x,feasible=all(demand<=ap_tol)&&supply[1]<=ap_tol,unmet=sum(demand),unused_initial=supply[1])
}
ap_transport_optimal <- function(m) {
  a <- which(m$allowed,arr.ind=TRUE)
  nr <- nrow(m$cost); nc <- ncol(m$cost)
  mat <- rbind(t(outer(a[,1],seq_len(nr),"=="))*1,
               t(outer(a[,2],seq_len(nc),"=="))*1)
  x <- matrix(0,nr,nc,dimnames=dimnames(m$cost))
  x[a] <- ap_lp_solve(m$cost[a],mat,c("=",rep("<=",nr-1),rep("=",nc)),c(m$supply,m$demand))
  list(x=x,feasible=TRUE,unmet=0,unused_initial=0)
}
ap_transport_result <- function(d,s,w,method) {
  m <- ap_transport_model(d,s,w)
  solution <- switch(method,northwest=ap_transport_greedy(m,"northwest"),
                     cheapest=ap_transport_greedy(m,"cheapest"),
                     optimal=ap_transport_optimal(m))
  x <- solution$x
  produced <- matrix(rowSums(x)[-1],nrow=3)
  plan <- ap_plan(d,s,rep(w,nrow(d)),produced[1,],produced[2,],produced[3,])
  if(!solution$feasible) plan$notes <- c(plan$notes,sprintf("Allocation incomplete: %.2f unfilled demand/target units; %.2f unused initial units. Not a feasible solution.",solution$unmet,solution$unused_initial))
  plan$allocation <- data.frame(Source=rownames(x),as.data.frame(x,check.names=FALSE),check.names=FALSE)
  plan$unit_cost <- data.frame(Source=rownames(m$cost),as.data.frame(ifelse(m$allowed,m$cost,NA_real_),check.names=FALSE),check.names=FALSE)
  plan$feasible <- solution$feasible
  plan
}
ap_transport <- function(d,s,w,method) {
  ap_scalar(w,"Fixed workforce")
  list(original=ap_transport_result(d,s,w,method),
       rounded=ap_transport_result(d,s,ceiling(pmax(w-ap_tol,0)),method),
       note="Fixed workforce; initial stock is mandatory, unused regular capacity incurs idle cost. Allocation uses marginal regular cost (regular minus idle), plus holding. Cheapest-cell is a heuristic, not guaranteed optimal; use Minimum cost LP for the optimum.")
}
# Disaggregation (setup-cost square-root rule). Minimize sum(K_j*d_j/Y_j)
# subject to sum(a_j*Y_j)=X. a_j is aggregate units per product unit.
ap_disaggregate <- function(df,X) {
  ap_scalar(X,"Aggregate production")
  if(ncol(df)<3||nrow(df)<1)stop("Enter family, annual demand, setup cost and optionally aggregate units per item.")
  fam <- trimws(as.character(df[[1]]))
  if(anyNA(fam)||any(!nzchar(fam))||anyDuplicated(fam))stop("Family names must be nonempty and unique.")
  d <- ap_num(suppressWarnings(as.numeric(df[[2]])),"Annual demand",TRUE)
  k <- ap_num(suppressWarnings(as.numeric(df[[3]])),"Setup cost",TRUE)
  a <- if(ncol(df)>=4)ap_num(suppressWarnings(as.numeric(df[[4]])),"Aggregate conversion",TRUE)else rep(1,length(d))
  weight <- sqrt(k*d/a)
  q <- X*weight/sum(a*weight)
  data.frame(Family=fam,Annual_demand=d,Setup_cost=k,Aggregate_per_item=a,
             Square_root_weight=weight,Product_quantity=q,Aggregate_quantity=a*q,
             Annual_setup_cost=if(X>0)k*d/q else NA_real_)
}
ap_read_text <- function(txt) {
  if(!nzchar(trimws(txt)))stop("Enter CSV data.")
  read.csv(text=txt,check.names=FALSE,stringsAsFactors=FALSE)
}
ap_upload <- function(file) {
  ext <- tolower(tools::file_ext(file$name))
  if(ext=="csv")read_csv_file(file$datapath)
  else if(ext %in% c("xls","xlsx"))read_excel_file(file$datapath)
  else stop("Upload CSV or Excel.")
}
ap_to_text <- function(df) paste(capture.output(write.csv(df,row.names=FALSE)),collapse="\n")
aggregate_ui <- function(id) {
  ns <- shiny::NS(id)
  num <- function(id,label,value,min=0,step=1) shiny::numericInput(ns(id),label,value,min=min,step=step)
  cond <- function(test,...) shiny::conditionalPanel(condition=test,ns=ns,...)
  shiny::sidebarLayout(
    shiny::sidebarPanel(
      shiny::selectInput(ns("method"),"Method",c("Chase (zero inventory)"="chase",
        "Level (constant workforce)"="level","Mixed plan"="mixed",
        "Linear programming"="lp","Transportation method"="transport",
        "Disaggregation (square-root rule)"="disagg")),
      cond("input.method !== 'disagg'",
        shiny::fileInput(ns("file"),"Upload periods (.csv, .xlsx, .xls)",accept=c(".csv",".xlsx",".xls")),
        shiny::textAreaInput(ns("data"),"Edit period data (CSV: period, demand, working days)",
          "Period,Demand,Working_days\nJan,1000,20\nFeb,1400,20\nMar,800,20",rows=6),
        shiny::helpText("Excel uses its first sheet. The first three columns are period, demand and working days; edit names directly above."),
        shiny::radioButtons(ns("k_mode"),"Productivity K",c("Manual"="manual","From historical data"="history")),
        cond("input.k_mode === 'manual'",num("K","Units per worker per day",10,0.0001,0.1)),
        cond("input.k_mode === 'history'",shiny::fileInput(ns("history_file"),"Upload historical productivity",accept=c(".csv",".xlsx",".xls")),
             shiny::textAreaInput(ns("history"),"Historical CSV: units, workers, days",
                "Units,Workers,Days\n1000,5,20\n1320,6,20",rows=4),
             shiny::helpText("K = total units / total worker-days.")),
        num("w0","Starting workforce",5),num("i0","Starting inventory",0),num("target","Target ending inventory",0),
        shiny::h4("Costs"),
        num("hire","Hiring / worker",200),num("fire","Firing / worker",300),
        num("regular","Regular production / unit",10),num("holding","Holding / unit / period",2),
        num("ot","Overtime production / unit",15),num("sub","Subcontract / unit",20),
        num("idle","Idle capacity / unit",10),
        cond("input.method === 'mixed'",shiny::uiOutput(ns("changes_ui"))),
        cond("input.method === 'lp' || input.method === 'transport'",
          shiny::checkboxInput(ns("allow_ot"),"Allow overtime",TRUE),
          cond("input.allow_ot",num("ot_pct","Overtime maximum (% of regular capacity)",20)),
          shiny::checkboxInput(ns("allow_sub"),"Allow subcontracting",TRUE),
          cond("input.allow_sub",num("sub_cap","Maximum subcontract units per period",500)),
          cond("input.method === 'lp'",shiny::checkboxInput(ns("allow_idle"),"Allow idle time",TRUE)),
          cond("input.method === 'transport'",
               num("fixed_w","Fixed workforce in each period",5,0,0.1),
               shiny::radioButtons(ns("transport_mode"),"Allocation method",
                 c("North-west corner"="northwest","Cheapest cell first (heuristic)"="cheapest",
                   "Minimum cost (LP optimum)"="optimal"),selected="northwest"))
        )
      ),
      cond("input.method === 'disagg'",
        shiny::fileInput(ns("families_file"),"Upload families",accept=c(".csv",".xlsx",".xls")),
        shiny::textAreaInput(ns("families"),"Family CSV: name, annual demand, setup cost, aggregate units/item",
           "Family,Demand,Setup,Aggregate_per_item\nA,1000,100,1\nB,2000,200,1\nC,1500,150,1",rows=6),
        shiny::radioButtons(ns("x_mode"),"Aggregate quantity",c("Manual"="manual","From last calculated plan"="plan")),
        cond("input.x_mode === 'manual'",num("X","Aggregate production quantity",1000)),
        cond("input.x_mode === 'plan'",shiny::uiOutput(ns("plan_period_ui")))
      ),
      shiny::actionButton(ns("run"),"Calculate",class="btn-primary"),
      shiny::helpText("Click Calculate again after changing any input. All monetary values must use the same currency.")
    ),
    shiny::mainPanel(
      shiny::uiOutput(ns("message")),
      shiny::uiOutput(ns("results_ui"))
    )
  )
}
aggregate_server <- function(id) {
  shiny::moduleServer(id,function(input,output,session) {
    for (pair in list(c("file","data"),c("history_file","history"),c("families_file","families"))) {
      local({src<-pair[1]; dst<-pair[2]
        shiny::observeEvent(input[[src]],{
          tryCatch(shiny::updateTextAreaInput(session,dst,value=ap_to_text(ap_upload(input[[src]]))),
                   error=function(e)shiny::showNotification(conditionMessage(e),type="error"))
        },ignoreInit=TRUE)
      })
    }
    last_plan <- shiny::reactiveVal(NULL)
    output$changes_ui <- shiny::renderUI({
      d <- tryCatch(ap_data(ap_read_text(input$data)),error=function(e)NULL)
      shiny::req(!is.null(d))
      shiny::checkboxGroupInput(session$ns("changes"),"Periods where workforce can change (first period is automatic)",
                                choices=setNames(seq_len(nrow(d))[-1],d$Period[-1]))
    })
    output$plan_period_ui <- shiny::renderUI({
      p <- last_plan()
      if(is.null(p))return(shiny::helpText("Calculate a planning method first."))
      shiny::selectInput(session$ns("plan_period"),"Period (original plan)",choices=setNames(seq_len(nrow(p)),p$Period))
    })
    result <- shiny::eventReactive(input$run,{
      tryCatch({
        method <- input$method
        if(method=="disagg") {
          X <- if(input$x_mode=="manual")input$X else {
            p<-last_plan()
            if(is.null(p)||!length(input$plan_period))stop("Calculate a plan and select its period first.")
            p$Production[as.integer(input$plan_period)]
          }
          return(list(ok=TRUE,method=method,table=ap_disaggregate(ap_read_text(input$families),X),X=X))
        }
        d <- ap_data(ap_read_text(input$data))
        K <- if(input$k_mode=="manual")input$K else {
          h<-ap_read_text(input$history)
          if(ncol(h)<3)stop("Historical data requires units, workers and days.")
          units<-ap_num(as.numeric(h[[1]]),"Historical units")
          workers<-ap_num(as.numeric(h[[2]]),"Historical workers",TRUE)
          days<-ap_num(as.numeric(h[[3]]),"Historical days",TRUE)
          sum(units)/sum(workers*days)
        }
        s <- ap_settings(K,input$w0,input$i0,input$target,
           list(hire=input$hire,fire=input$fire,regular=input$regular,holding=input$holding,
                overtime=input$ot,subcontract=input$sub,idle=input$idle),
           if(isTRUE(input$allow_ot))input$ot_pct/100 else 0,
           if(isTRUE(input$allow_sub))input$sub_cap else 0)
        p <- if(method=="lp")ap_lp(d,s,isTRUE(input$allow_idle)) else
          if(method=="transport")ap_transport(d,s,input$fixed_w,input$transport_mode) else
          ap_heuristic(d,s,method,as.integer(input$changes))
        if(!length(p$original$notes))last_plan(p$original$table)
        c(list(ok=TRUE,method=method,K=K,s=s),p)
      },error=function(e)list(ok=FALSE,message=conditionMessage(e)))
    },ignoreInit=TRUE)
    ready <- shiny::reactive({r<-result();shiny::req(r$ok);r})
    plan_ready <- shiny::reactive({r<-ready();shiny::req(r$method!="disagg");r})
    output$message <- shiny::renderUI({
      if(input$run==0)return(shiny::helpText("Enter data and click Calculate."))
      r<-result()
      if(!r$ok)return(shiny::div(class="alert alert-warning",r$message))
      if(r$method=="disagg")return(shiny::h4(sprintf("Disaggregated %.2f aggregate units",r$X)))
      shiny::tagList(shiny::h4(sprintf("Productivity K = %.4f",r$K)),
        shiny::tags$p(r$note),
        if(length(r$original$notes))shiny::div(class="alert alert-warning",paste("Original:",paste(r$original$notes,collapse=" "))),
        if(length(r$rounded$notes))shiny::div(class="alert alert-warning",paste("Rounded:",paste(r$rounded$notes,collapse=" "))))
    })
    output$results_ui <- shiny::renderUI({
      r<-ready();ns<-session$ns
      if(r$method=="disagg")return(shiny::tagList(shiny::h4("Family allocation"),shiny::tableOutput(ns("disagg_table")),
        shiny::plotOutput(ns("disagg_plot")),shiny::helpText("Continuous allocation minimizes annual setup cost; quantities are not rounded.")))
      shiny::tagList(
        shiny::h4("Cost comparison"),shiny::tableOutput(ns("costs")),
        shiny::plotOutput(ns("cumulative"),height="340px"),
        shiny::tabsetPanel(
          shiny::tabPanel("Original plan",shiny::tableOutput(ns("original"))),
          shiny::tabPanel("Rounded workforce",shiny::tableOutput(ns("rounded"))),
          if(r$method=="transport")shiny::tabPanel("Transportation allocation",shiny::h4("Original"),shiny::tableOutput(ns("allocation")),
             shiny::h4("Rounded"),shiny::tableOutput(ns("allocation_rounded")),
             shiny::h4("Marginal unit costs (blank = forbidden)"),shiny::tableOutput(ns("unit_cost"))))
      )
    })
    output$costs<-shiny::renderTable({r<-plan_ready();data.frame(Cost=names(r$original$costs),Original=unname(r$original$costs),Rounded=unname(r$rounded$costs))},digits=2)
    output$original<-shiny::renderTable(plan_ready()$original$table,digits=2)
    output$rounded<-shiny::renderTable(plan_ready()$rounded$table,digits=2)
    output$allocation<-shiny::renderTable(plan_ready()$original$allocation,digits=2)
    output$allocation_rounded<-shiny::renderTable(plan_ready()$rounded$allocation,digits=2)
    output$unit_cost<-shiny::renderTable(plan_ready()$original$unit_cost,digits=2,na="-")
    output$cumulative<-shiny::renderPlot({
      r<-plan_ready();a<-r$original$table;b<-r$rounded$table;n<-nrow(a)
      net<-cumsum(a$Demand)-r$s$i0;net[n]<-net[n]+r$s$target
      y<-cbind(net,cumsum(a$Production),cumsum(b$Production))
      matplot(seq_len(n),y,type="o",pch=c(16,1,17),lty=c(1,2,3),col=c("black","steelblue","firebrick"),
              xaxt="n",xlab="Period",ylab="Aggregate units",main="Cumulative production vs. net demand")
      axis(1,at=seq_len(n),labels=a$Period,las=2,cex.axis=.8)
      legend("topleft",c("Net demand incl. final target","Original","Rounded"),col=c("black","steelblue","firebrick"),lty=c(1,2,3),pch=c(16,1,17),bty="n")
    })
    output$disagg_table<-shiny::renderTable({r<-ready();shiny::req(r$method=="disagg");r$table},digits=3)
    output$disagg_plot<-shiny::renderPlot({r<-ready();shiny::req(r$method=="disagg");barplot(r$table$Aggregate_quantity,names.arg=r$table$Family,col="steelblue",ylab="Aggregate units",main="Disaggregated production")})
  })
}
