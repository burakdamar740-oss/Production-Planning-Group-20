# Assignment 5: Inventory Planning.
# Demand, production, holding costs, and lead times are converted to years.
# Day = working day; week = 1/52 year; month = 1/12 year.
iv_num <- function(x,label,positive=FALSE) {
  z<-suppressWarnings(as.numeric(x))
  if(!length(z)||any(!is.finite(z))||any(z<0)||(positive&&any(z<=0)))
    stop(paste(label,if(positive)"must be positive and finite."else"must be non-negative and finite."))
  z
}
iv_scalar <- function(x,label,positive=FALSE) {
  if(length(x)!=1)stop(paste(label,"must be a single value."))
  iv_num(x,label,positive)
}
iv_periods <- function(unit,days) {
  days<-iv_scalar(days,"Working days per year",TRUE)
  if(days!=floor(days)||days>366)stop("Working days per year must be a whole number up to 366.")
  switch(unit,day=days,week=52,month=12,year=1,stop("Unknown time unit."))
}
iv_annual <- function(rate,unit,days) iv_scalar(rate,"Rate",TRUE)*iv_periods(unit,days)
iv_years <- function(time,unit,days) iv_scalar(time,"Lead time")/iv_periods(unit,days)
iv_round <- function(x) ceiling(x-1e-10*pmin(1,abs(x)))
iv_holding <- function(mode,h,h_unit,interest,cost,days) {
  if(mode=="direct")return(iv_annual(h,h_unit,days))
  iv_scalar(interest,"Annual holding rate",TRUE)*iv_scalar(cost,"Unit cost",TRUE)/100
}
iv_abc <- function(df,a=80,b=95) {
  a<-iv_scalar(a,"A threshold",TRUE);b<-iv_scalar(b,"B threshold",TRUE)
  if(a>=b||b>=100)stop("Thresholds must satisfy 0 < A < B < 100.")
  if(ncol(df)<3||nrow(df)<1)stop("Enter item code, annual demand and unit cost.")
  code<-trimws(as.character(df[[1]]))
  if(anyNA(code)||any(!nzchar(code))||anyDuplicated(code))stop("Item codes must be nonempty and unique.")
  d<-iv_num(df[[2]],"Annual demand");c<-iv_num(df[[3]],"Unit cost")
  z<-data.frame(Item=code,Annual_demand=d,Unit_cost=c,Annual_value=d*c)
  if(!is.finite(sum(z$Annual_value))||sum(z$Annual_value)<=0)stop("Total annual value must be positive and finite.")
  z<-z[order(-z$Annual_value,z$Item),,drop=FALSE];rownames(z)<-NULL
  z$Value_pct<-100*z$Annual_value/sum(z$Annual_value)
  z$Cumulative_pct<-cumsum(z$Value_pct)
  prev<-c(0,head(z$Cumulative_pct,-1))
  # Keep the item that crosses a threshold in the preceding class.
  z$Class<-ifelse(prev<a-1e-9,"A",ifelse(prev<b-1e-9,"B","C"))
  z
}
iv_eoq <- function(D,K,h,L,cost=0,days=250) {
  D<-iv_scalar(D,"Annual demand",TRUE);K<-iv_scalar(K,"Order cost",TRUE)
  h<-iv_scalar(h,"Annual holding cost",TRUE);L<-iv_scalar(L,"Lead time in years")
  cost<-iv_scalar(cost,"Unit cost");days<-iv_periods("day",days)
  q0<-sqrt(2*D*K/h);q<-max(1,iv_round(q0));T<-q/D
  exact_R<-D*L;R<-iv_round(exact_R)
  # Just before placing an order, receipt-first convention at exact ties.
  outstanding<-if(L==0)0 else max(0,iv_round(L/T)-1)
  on_hand_at_order<-R-outstanding*q
  order_cost<-D*K/q;holding_cost<-h*q/2
  list(q=q,q0=q0,T=T,L=L,R=R,exact_R=exact_R,outstanding=outstanding,
       on_hand_at_order=on_hand_at_order,D=D,days=days,
       policy=data.frame(EOQ_continuous=q0,Order_quantity=q,Orders_per_year=D/q,
         Cycle_working_days=T*days,Lead_time_working_days=L*days,
         Reorder_point_exact=exact_R,Reorder_point=R,Orders_already_on_way=outstanding,
         On_hand_at_order_equivalent=on_hand_at_order,Annual_ordering_cost=order_cost,
         Annual_holding_cost=holding_cost,Annual_relevant_cost=order_cost+holding_cost,
         Annual_purchase_cost=D*cost,Annual_total_cost=order_cost+holding_cost+D*cost))
}
iv_epq <- function(D,P,K,h,cost=0,days=250) {
  D<-iv_scalar(D,"Annual demand",TRUE);P<-iv_scalar(P,"Annual production rate",TRUE)
  K<-iv_scalar(K,"Setup cost",TRUE);h<-iv_scalar(h,"Annual holding cost",TRUE)
  cost<-iv_scalar(cost,"Unit cost");days<-iv_periods("day",days)
  if(P<=D)stop("Production rate P must be greater than demand rate.")
  f<-1-D/P;q0<-sqrt(2*D*K/(h*f));q<-max(1,iv_round(q0))
  T<-q/D;up<-q/P;down<-T-up;peak<-q*f
  setup<-D*K/q;hold<-h*peak/2
  list(q=q,q0=q0,T=T,up=up,down=down,peak=peak,days=days,D=D,P=P,
       policy=data.frame(EPQ_continuous=q0,Lot_quantity=q,Lots_per_year=D/q,
         Uptime_working_days=up*days,Downtime_working_days=down*days,
         Cycle_working_days=T*days,Maximum_inventory=peak,
         Annual_setup_cost=setup,Annual_holding_cost=hold,
         Annual_relevant_cost=setup+hold,Annual_production_cost=D*cost,
         Annual_total_cost=setup+hold+D*cost))
}
iv_breaks <- function(df) {
  if(ncol(df)<2||nrow(df)<1)stop("Enter minimum quantity and unit price for every range.")
  lower<-iv_num(df[[1]],"Minimum quantity")
  price<-iv_num(df[[2]],"Unit price",TRUE)
  if(any(lower!=floor(lower))||!lower[1]%in%c(0,1)||any(diff(lower)<=0))
    stop("Price break quantities must be whole, strictly increasing, and start at 0 or 1.")
  if(any(diff(price)>0))stop("All-units discount prices must be non-increasing.")
  data.frame(Minimum=pmax(lower,1),Price=price)
}
iv_discount <- function(D,K,breaks,mode,h,h_unit,interest,days) {
  D<-iv_scalar(D,"Annual demand",TRUE);K<-iv_scalar(K,"Order cost",TRUE)
  n<-nrow(breaks);lo<-breaks$Minimum;hi<-c(lo[-1]-1,Inf);price<-breaks$Price
  if(any(hi<lo))stop("Price ranges must contain at least one positive integer quantity.")
  holds<-vapply(price,function(c)iv_holding(mode,h,h_unit,interest,c,days),numeric(1))
  eoq<-sqrt(2*D*K/holds)
  # For continuous feasibility, the upper break is exclusive.
  realizable<-eoq>=lo & eoq<c(lo[-1],Inf)
  q<-pmax(lo,pmin(hi,iv_round(eoq)))
  ordering<-D*K/q;holding<-holds*q/2;purchase<-D*price
  total<-ordering+holding+purchase
  tab<-data.frame(Minimum=lo,Maximum=hi,Unit_price=price,Annual_holding_per_unit=holds,
     EOQ=eoq,EOQ_realizable=realizable,Candidate=q,Ordering=ordering,Holding=holding,
     Purchase=purchase,Total_cost=total)
  best<-which.min(total)
  tab$Selected<-seq_len(n)==best
  list(table=tab,best=best,q=q[best],price=price[best],cost=total[best],
       policy=data.frame(Order_quantity=q[best],Unit_price=price[best],
                         Orders_per_year=D/q[best],Cycle_working_days=q[best]/D*days,
                         Annual_ordering_cost=ordering[best],Annual_holding_cost=holding[best],
                         Annual_purchase_cost=purchase[best],Annual_total_cost=total[best]),
       D=D,K=K)
}
iv_discrete <- function(df) {
  if(ncol(df)<2||!nrow(df))stop("Enter demand and probability.")
  demand<-iv_num(df[[1]],"Demand");prob<-iv_num(df[[2]],"Probability")
  if(any(demand!=floor(demand)))stop("Discrete demand values must be whole units.")
  frequencies<-all(prob==floor(prob))&&sum(prob)>1
  if(!frequencies&&abs(sum(prob)-1)>0.011)stop("Enter probabilities that sum to 1, or whole-number frequencies.")
  z<-aggregate(prob,list(Demand=demand),sum);names(z)[2]<-"Probability"
  z<-z[order(z$Demand),,drop=FALSE];z<-z[z$Probability>0,,drop=FALSE]
  z$Probability<-z$Probability/sum(z$Probability)
  z$Cumulative<-cumsum(z$Probability);z
}
iv_newsvendor <- function(c,p,v,penalty,u,distribution,mu=NULL,sigma=NULL,discrete=NULL) {
  c<-iv_scalar(c,"Unit cost",TRUE);p<-iv_scalar(p,"Selling price",TRUE)
  v<-iv_scalar(v,"Salvage value");penalty<-iv_scalar(penalty,"Lost-customer penalty")
  u<-iv_scalar(u,"Starting inventory")
  if(u!=floor(u))stop("Starting inventory must be a whole number.")
  co<-c-v;cu<-p-c+penalty
  if(co<=0||cu<=0||p<c)stop("Require salvage value below unit cost, selling price at least unit cost, and a positive underage cost.")
  cr<-cu/(co+cu)
  if(distribution=="normal"){
    mu<-iv_scalar(mu,"Mean demand");sigma<-iv_scalar(sigma,"Standard deviation",TRUE)
    q0<-max(0,qnorm(cr,mu,sigma))
    loss<-function(q){z<-(q-mu)/sigma;excess<-(q-mu)*pnorm(z)+sigma*dnorm(z)
      shortage<-(mu-q)*pnorm(z,lower.tail=FALSE)+sigma*dnorm(z)
      c(Excess=max(0,excess),Shortage=max(0,shortage))}
  }else if(distribution=="discrete"){
    if(is.null(discrete)||!nrow(discrete))stop("Enter a discrete demand distribution.")
    q0<-discrete$Demand[which(discrete$Cumulative>=cr-1e-12)[1]]
    loss<-function(q)c(Excess=sum(pmax(q-discrete$Demand,0)*discrete$Probability),
                       Shortage=sum(pmax(discrete$Demand-q,0)*discrete$Probability))
  }else stop("Unknown demand distribution.")
  target<-iv_round(q0);order<-max(0,target-u);stock<-u+order;ls<-loss(stock)
  list(q0=q0,target=target,order=order,stock=stock,co=co,cu=cu,cr=cr,loss=loss,
       policy=data.frame(Overage_cost=co,Underage_cost=cu,Critical_ratio=cr,
         Q_continuous=q0,Target_stock=target,Starting_inventory=u,Order_quantity=order,
         Stock_after_order=stock,Expected_excess=unname(ls["Excess"]),Expected_shortage=unname(ls["Shortage"]),
         Expected_mismatch_cost=co*ls["Excess"]+cu*ls["Shortage"],row.names=NULL),
       discrete=discrete,mu=mu,sigma=sigma,distribution=distribution)
}
iv_csv <- function(txt) {
  if(!nzchar(trimws(txt)))stop("Enter CSV data.")
  read.csv(text=txt,check.names=FALSE,stringsAsFactors=FALSE)
}
iv_upload <- function(f) {
  ext<-tolower(tools::file_ext(f$name))
  if(ext=="csv")read_csv_file(f$datapath)else if(ext%in%c("xls","xlsx"))read_excel_file(f$datapath)
  else stop("Upload CSV or Excel.")
}
iv_as_text <- function(df) paste(capture.output(write.csv(df,row.names=FALSE)),collapse="\n")
iv_sample <- function(method) {
  common<-data.frame(field=c("demand","demand_unit","days","order_cost","h_mode","holding","holding_unit","interest","unit_cost"),
     value=c("1200","year","250","50","direct","2","year","20","10"))
  if(method=="eoq")return(rbind(common,data.frame(field=c("lead","lead_unit"),value=c("10","day"))))
  if(method=="epq")return(rbind(common,data.frame(field=c("production","production_unit"),value=c("3600","year"))))
  if(method=="discount")return(common[common$field!="unit_cost",])
  data.frame(field=c("unit_cost","selling","salvage","penalty","starting","dist","mu","sigma"),
             value=c(10,20,4,0,0,"normal",100,20))
}
inventory_ui <- function(id) {
  ns<-shiny::NS(id)
  num<-function(id,label,value,min=0,step=1)shiny::numericInput(ns(id),label,value,min=min,step=step)
  unit<-function(id,label,selected="year")shiny::selectInput(ns(id),label,c("Working day"="day","Week"="week","Month"="month","Year"="year"),selected)
  cond<-function(test,...)shiny::conditionalPanel(condition=test,ns=ns,...)
  shiny::sidebarLayout(shiny::sidebarPanel(
    shiny::selectInput(ns("method"),"Method",c("ABC analysis"="abc","EOQ and reorder point"="eoq",
      "Production lot size (EPQ)"="epq","All-units quantity discount"="discount","Single period (Newsvendor)"="news")),
    cond("input.method === 'abc'",
      shiny::fileInput(ns("abc_file"),"Upload item list (.csv, .xlsx, .xls)",accept=c(".csv",".xlsx",".xls")),
      shiny::textAreaInput(ns("abc_data"),"Item code, annual demand, unit cost (editable CSV)",
        "Item,Annual_demand,Unit_cost\nA101,1200,10\nB202,500,5\nC303,100,2\nD404,200,1",rows=7),
      num("a","Class A cumulative limit (%)",80,1),num("b","Class B cumulative limit (%)",95,1)),
    cond("input.method !== 'abc'",
      shiny::fileInput(ns("item_file"),"Upload single-item inputs (CSV or Excel; field,value)",accept=c(".csv",".xlsx",".xls")),
      shiny::downloadButton(ns("template"),"Download input template"),
      shiny::helpText("Or enter values manually below. The template identifies the accepted field names. Excel uses its first sheet.")),
    cond("['eoq','epq','discount'].indexOf(input.method) >= 0",
      num("demand","Demand per selected time unit",1200,0,.1),unit("demand_unit","Demand time unit"),
      num("days","Working days per year",250,1),num("order_cost","Ordering / setup cost",50,0,.1),
      shiny::radioButtons(ns("h_mode"),"Holding cost entry",c("Direct h"="direct","Annual rate I × unit cost"="rate")),
      cond("input.h_mode === 'direct'",num("holding","Holding cost per unit per selected time unit",2,0,.01),unit("holding_unit","Holding cost time unit")),
      cond("input.h_mode === 'rate'",num("interest","Annual holding rate (%)",20,0,.1)),
      shiny::helpText("Rates are converted to years. A week is 1/52 year; a month is 1/12 year. Costs use one currency."),
      cond("input.method === 'eoq'",num("lead","Lead time",10,0,.1),unit("lead_unit","Lead time unit","day")),
      cond("input.method === 'epq'",num("production","Production rate",3600,0,.1),unit("production_unit","Production time unit")),
      cond("input.method === 'discount'",
        shiny::fileInput(ns("breaks_file"),"Upload price breaks",accept=c(".csv",".xlsx",".xls")),
        shiny::textAreaInput(ns("breaks_data"),"Editable price breaks (minimum quantity, unit price)",
          "Minimum,Price\n1,10\n500,9.5\n1000,9",rows=6),
        shiny::helpText("Add as many rows as needed. Each price applies to all units ordered."))
    ),
    cond("input.method !== 'abc' && input.method !== 'discount'",num("unit_cost","Unit purchase / production cost",10,0,.01)),
    cond("input.method === 'news'",
      num("selling","Selling price",20,0,.01),num("salvage","Salvage value",4,0,.01),
      num("penalty","Penalty per lost unit (optional)",0,0,.01),num("starting","Starting inventory",0),
      shiny::radioButtons(ns("dist"),"Single-period demand distribution",c("Normal"="normal","Discrete"="discrete")),
      cond("input.dist === 'normal'",num("mu","Mean demand",100,0,.1),num("sigma","Standard deviation",20,0,.1),
        shiny::helpText("Normal demand is a continuous approximation; negative demand probability should be negligible.")),
      cond("input.dist === 'discrete'",
        shiny::fileInput(ns("discrete_file"),"Upload demand distribution",accept=c(".csv",".xlsx",".xls")),
        shiny::textAreaInput(ns("discrete_data"),"Demand, probability (editable CSV)",
          "Demand,Probability\n60,0.2\n100,0.5\n140,0.3",rows=6))),
    shiny::actionButton(ns("calculate"),"Calculate",class="btn-primary"),
    shiny::helpText("Recalculate after editing inputs. Quantities and reorder points round up to whole units.")
  ),shiny::mainPanel(
    shiny::uiOutput(ns("summary")),shiny::uiOutput(ns("results_ui")),
    shiny::plotOutput(ns("plot"),height="420px")
  ))
}
inventory_server <- function(id) {
  shiny::moduleServer(id,function(input,output,session){
    for(pair in list(c("abc_file","abc_data"),c("breaks_file","breaks_data"),c("discrete_file","discrete_data")))local({
      src<-pair[1];dst<-pair[2]
      shiny::observeEvent(input[[src]],{
        tryCatch(shiny::updateTextAreaInput(session,dst,value=iv_as_text(iv_upload(input[[src]]))),
                 error=function(e)shiny::showNotification(conditionMessage(e),type="error"))
      },ignoreInit=TRUE)
    })
    output$template<-shiny::downloadHandler(
      filename=function()paste0(input$method,"_inputs.csv"),
      content=function(file)write.csv(iv_sample(input$method),file,row.names=FALSE))
    shiny::observeEvent(input$item_file,{
      tryCatch({
        df<-iv_upload(input$item_file)
        if(ncol(df)<2||!nrow(df))stop("Use the field,value template.")
        fields<-trimws(tolower(as.character(df[[1]])));values<-trimws(as.character(df[[2]]))
        allowed<-iv_sample(input$method)$field
        if(anyNA(fields)||any(!fields%in%allowed)||anyDuplicated(fields))stop("Unknown or duplicate input field. Use the template for this method.")
        if(anyNA(values)||any(!nzchar(values)))stop("Missing input values.")
        enums<-list(demand_unit=c("day","week","month","year"),lead_unit=c("day","week","month","year"),
          production_unit=c("day","week","month","year"),holding_unit=c("day","week","month","year"),
          h_mode=c("direct","rate"),dist=c("normal","discrete"))
        # Validate all fields before updating any control.
        for(i in seq_along(fields)){
          key<-fields[i];val<-values[i]
          if(key%in%names(enums)){
            if(!val%in%enums[[key]])stop(paste("Invalid choice for",key))
          }else iv_scalar(val,key)
        }
        for(i in seq_along(fields)){
          key<-fields[i];val<-values[i]
          if(key%in%c("h_mode","dist"))shiny::updateRadioButtons(session,key,selected=val)
          else if(key%in%names(enums))shiny::updateSelectInput(session,key,selected=val)
          else shiny::updateNumericInput(session,key,value=as.numeric(val))
        }
        shiny::showNotification("Inputs loaded. Click Calculate.",type="message")
      },error=function(e)shiny::showNotification(conditionMessage(e),type="error"))
    },ignoreInit=TRUE)
    result<-shiny::eventReactive(input$calculate,{
      tryCatch({
        m<-input$method
        if(m=="abc"){
          z<-iv_abc(iv_csv(input$abc_data),input$a,input$b)
          return(list(ok=TRUE,m=m,policy=z,a=input$a,b=input$b,
            summary=sprintf("Class A: %d items; B: %d items; C: %d items. Review high-value A items most closely.",sum(z$Class=="A"),sum(z$Class=="B"),sum(z$Class=="C"))))
        }
        if(m=="news"){
          r<-iv_newsvendor(input$unit_cost,input$selling,input$salvage,input$penalty,input$starting,input$dist,
             input$mu,input$sigma,if(input$dist=="discrete")iv_discrete(iv_csv(input$discrete_data))else NULL)
          return(c(list(ok=TRUE,m=m,summary=sprintf("Order %g units now to reach a stock level of %g; no additional order is needed if starting stock is already sufficient. Expected mismatch cost: %.2f.",r$order,r$stock,r$policy$Expected_mismatch_cost)),r))
        }
        D<-iv_annual(input$demand,input$demand_unit,input$days)
        K<-iv_scalar(input$order_cost,"Ordering or setup cost",TRUE)
        if(m=="discount"){
          r<-iv_discount(D,K,iv_breaks(iv_csv(input$breaks_data)),input$h_mode,input$holding,input$holding_unit,input$interest,input$days)
          return(c(list(ok=TRUE,m=m,summary=sprintf("Order %g units at a unit price of %.2f about every %.2f working days; annual total cost %.2f.",r$q,r$price,r$policy$Cycle_working_days,r$cost)),r))
        }
        h<-iv_holding(input$h_mode,input$holding,input$holding_unit,input$interest,input$unit_cost,input$days)
        if(m=="eoq"){
          r<-iv_eoq(D,K,h,iv_years(input$lead,input$lead_unit,input$days),input$unit_cost,input$days)
          return(c(list(ok=TRUE,m=m,summary=sprintf("Order %g units when the stock on hand falls to %g units%s; about every %.2f working days; annual total cost %.2f.",r$q,r$on_hand_at_order,if(r$outstanding>0)sprintf(" with %g order(s) already on the way (reorder point R = %g counts stock on hand plus on order)",r$outstanding,r$R)else "",r$T*r$days,r$policy$Annual_total_cost)),r))
        }
        if(m=="epq"){
          r<-iv_epq(D,iv_annual(input$production,input$production_unit,input$days),K,h,input$unit_cost,input$days)
          return(c(list(ok=TRUE,m=m,summary=sprintf("Produce %g units every %.2f working days; run production for %.2f days, then stop for %.2f days; annual total cost %.2f.",r$q,r$T*r$days,r$up*r$days,r$down*r$days,r$policy$Annual_total_cost)),r))
        }
        stop("Unknown method.")
      },error=function(e)list(ok=FALSE,message=conditionMessage(e)))
    },ignoreInit=TRUE)
    ready<-shiny::reactive({r<-result();shiny::req(r$ok);r})
    output$summary<-shiny::renderUI({
      if(input$calculate==0)return(shiny::helpText("Enter data and click Calculate."))
      r<-result()
      if(!r$ok)return(shiny::div(class="alert alert-warning",r$message))
      shiny::tagList(shiny::div(class="alert alert-info",r$summary),
        if(r$m=="abc")shiny::helpText("The item crossing a cumulative limit remains in the preceding class. Ties are ordered by item code."),
        if(r$m=="eoq")shiny::helpText("Reorder point is inventory position (on hand + on order), not physical stock. At an exact arrival/order tie, receipt is processed first. The graph shows physical inventory after deliveries."),
        if(r$m=="discount")shiny::helpText("Each candidate is the upward-rounded EOQ clipped to the feasible integer range. Costs include purchasing; the lowest candidate cost wins."),
        if(r$m=="news")shiny::helpText("Q* is the target stock. Actual order is max(rounded Q* - starting inventory, 0). Expected mismatch cost is overage plus underage cost, not total accounting expenditure."))
    })
    output$results_ui<-shiny::renderUI({
      r<-ready();ns<-session$ns
      shiny::tagList(
        shiny::h4(if(r$m=="abc")"ABC classification"else"Policy results"),
        shiny::div(style="overflow-x:auto;",shiny::tableOutput(ns("policy"))),
        shiny::downloadButton(ns("export"),"Download results (CSV)"),
        if(r$m=="discount")shiny::tagList(shiny::h4("Price range comparison"),shiny::div(style="overflow-x:auto;",shiny::tableOutput(ns("comparison")))),
        if(r$m=="news"&&r$distribution=="discrete")shiny::tagList(shiny::h4("Discrete demand distribution"),shiny::tableOutput(ns("distribution")))
      )
    })
    output$policy<-shiny::renderTable(ready()$policy,digits=4)
    output$comparison<-shiny::renderTable({r<-ready();shiny::req(r$m=="discount");r$table},digits=4)
    output$distribution<-shiny::renderTable({r<-ready();shiny::req(r$m=="news",r$distribution=="discrete");r$discrete},digits=4)
    output$export<-shiny::downloadHandler(filename=function()paste0(ready()$m,"_results.csv"),
      content=function(file)write.csv(ready()$policy,file,row.names=FALSE))
    output$plot<-shiny::renderPlot({
      r<-ready()
      if(r$m=="abc"){
        z<-r$policy;n<-nrow(z);cols<-c(A="steelblue",B="darkorange",C="grey65")[z$Class]
        bp<-barplot(z$Value_pct,names.arg=if(n<=30)z$Item else rep("",n),las=2,col=cols,
          ylim=c(0,100),ylab="Share of annual value (%)",main="ABC Pareto chart")
        lines(bp,z$Cumulative_pct,type="o",pch=16,cex=.65,col="black")
        abline(h=c(r$a,r$b),lty=2,col="grey40")
        legend("right",c("A","B","C","Cumulative share"),fill=c("steelblue","darkorange","grey65",NA),
               border=c("steelblue","darkorange","grey65",NA),lty=c(NA,NA,NA,1),col=c(NA,NA,NA,"black"),bty="n")
      }else if(r$m=="eoq"){
        T<-r$T*r$days
        x<-as.vector(rbind((0:3)*T,(1:4)*T));y<-rep(c(r$q,0),4)
        plot(x,y,type="l",lwd=2,col="steelblue",xlab="Working days",ylab="On-hand inventory",
             main="Inventory cycle (physical stock)",ylim=c(0,r$q*1.1))
        if(r$on_hand_at_order>=0&&r$on_hand_at_order<=r$q){
          abline(h=r$on_hand_at_order,lty=2,col="firebrick")
          legend("topright","On-hand equivalent at reorder",lty=2,col="firebrick",bty="n")
        }
      }else if(r$m=="epq"){
        T<-r$T*r$days;up<-r$up*r$days
        x<-as.vector(rbind((0:3)*T,(0:3)*T+up,(1:4)*T));y<-rep(c(0,r$peak,0),4)
        plot(x,y,type="l",col="steelblue",lwd=2,xlab="Working days",ylab="On-hand inventory",main="Production inventory cycle")
      }else if(r$m=="discount"){
        z<-r$table;n<-nrow(z);xmax<-max(z$Candidate,z$Minimum,z$EOQ,1)*1.35
        xx<-lapply(seq_len(n),function(i)seq(z$Minimum[i],min(z$Maximum[i],xmax),length.out=150))
        yy<-lapply(seq_len(n),function(i)r$D*r$K/xx[[i]]+z$Annual_holding_per_unit[i]*xx[[i]]/2+r$D*z$Unit_price[i])
        yr<-range(c(unlist(yy),z$Total_cost));plot(NA,xlim=c(1,xmax),ylim=yr,xlab="Order quantity",ylab="Annual total cost",main="Feasible all-units price curves")
        cols<-grDevices::rainbow(n,s=.6,v=.7)
        for(i in seq_len(n))lines(xx[[i]],yy[[i]],col=cols[i],lwd=2)
        points(z$Candidate,z$Total_cost,pch=1,col=cols);points(r$q,r$cost,pch=16,col="black",cex=1.5)
        if(n<=15)legend("topright",paste("Price",z$Unit_price),col=cols,lty=1,bty="n",cex=.8)
      }else if(r$m=="news"){
        if(r$distribution=="normal"){
          x<-seq(0,max(r$mu+4*r$sigma,r$stock*1.1,1),length.out=250);y<-pnorm(x,r$mu,r$sigma)
          plot(x,y,type="l",col="steelblue",lwd=2,ylim=c(0,1),xlab="Demand / target units",ylab="Cumulative probability",main="Newsvendor critical ratio")
        }else{
          x<-c(0,r$discrete$Demand,max(r$discrete$Demand,r$stock)+1)
          y<-c(0,r$discrete$Cumulative,1)
          plot(x,y,type="s",col="steelblue",lwd=2,ylim=c(0,1),xlab="Demand / target units",ylab="Cumulative probability",main="Newsvendor critical ratio")
        }
        abline(h=r$cr,v=r$target,lty=2,col="firebrick");points(r$target,r$cr,pch=16,col="firebrick")
      }
    })
  })
}
