# EC/IC50 curve fitter

library(drc)
library(tidyverse)



#define equation for the 4-param logistic equation
hill = function(x, params){ #x=doses, y=surv, params are the 4 params to sweep through
  b=params[1] # slope
  c=params[2] # lower bound
  d=params[3] # upper bound
  f=params[4] # inflection point
  
  ((d-c)/(1+(x/f)^b) + c)
}




#data should be 5 columns:
# drug (full drug name, lowercase)
# dose (conc)
# unit (unit of conc)
# rep (curve ID)
# pct_surv (read output)

#drug should just be the full name of the drug

#n_reps is how many replicates/curve IDs there are

find_ec50 = function(data, cycle, er, drug, n_reps, conc_unit){
  #fit 4-param hill function

  #define mean squared error of predicted vs actual survival; this function will be minimized by optim
  mse = function(params, doses, surv){ 
    mean(((hill(x=doses, params))-surv)^2)
  }
  #inverse of the LL.4, input is surv=50 and output is the associated dose; enter params from optim
  ic50 = function(b,c,d,e, x=.50){
    ic50=f*(((d-c)/(x-c)-1)^(1/b))
    return(ic50)
  }
  

  #set starting values to sweep from
  drc_fit = drm(pct_surv~dose, curveid=rep,
                data=data,
                fct=LL.4(names=c("b","c", "d", "e")))
  
  params = c(b = rowMeans(drc_fit[["parmMat"]])[1],
             c = rowMeans(drc_fit[["parmMat"]])[2],
             d = rowMeans(drc_fit[["parmMat"]])[3],
             f = rowMeans(drc_fit[["parmMat"]])[4])

  #initialize df to store the data
  temp_ec50 = data.frame(matrix(nrow=n_reps, ncol=7))
  colnames(temp_ec50) = c("drug", "cycle", "er", "rep", "ec50", "ic50", "unit")
  #store params to plot later
  fits = list()
  
  
  
  for(i in 1:n_reps){ #run through each replicate individually
    rep_names = unique(data$rep)
    data_rep = data %>% 
      filter(rep==as.character(rep_names[i]))
    
    #find true params for hill function
    opt_par = optim( #gradient descent ("sweep" kinda) through a bunch of params until mse minimized and then gives back the optimized params
        fn=mse, 
        par = params, 
        doses = data_rep$dose,
        surv = data_rep$pct_surv,
        method="Nelder-Mead")
    
    #define the params
    b=opt_par[["par"]][["b"]] #hill slope
    c=opt_par[["par"]][["c"]] #lower asymptot
    d=opt_par[["par"]][["d"]] #upper asymp
    f=opt_par[["par"]][["f"]] #ED50
    
    #use params to find ic50
    ic = ic50(b,c,d,e)
    
    #store calculated values for plotting later
    temp_ec50[i,] = c(drug, cycle, er,
                      rep_names[i],
                      round(f,6), 
                      round(ic,6),
                      conc_unit)
    fits[[i]] = c(b,c,d,f)
  }
  

  #Plot curve w/ points
  up = function(x){ #capitalize first letter of a string
    paste(toupper(substring(x, 1, 1)),
          tolower(substring(x, 2, nchar(x))),
          sep = "")
  }
  
  # colors=c("#d1495b","#f79256","#edae49","#588157","#00798c","#9f86c0")
  # colors2=c("#720026","#fb5607","#ca6702","#415d43","#335c67","#5a189a")
  # colors3=c("#4f000b","#bc3908","#6e4c0d","#132a13","#1d2d44","#3c096c")
  colors=c("#d1495b","#00798c","#9d4edd")
  colors2=c("#720026","#335c67","#5a189a")
  colors3=c("#4f000b","#1d2d44","#3c096c")
  
  p = ggplot(data, aes(x=dose,y=pct_surv, col=rep))+
    geom_point(alpha=0.6)+ #plot actual data points
    scale_color_manual(values=colors[1:n_reps]) + #color reps
    scale_x_continuous(trans="log2") +
    labs(title=paste(drug, "Dose Response - ", toupper(cycle), ", ", toupper(er)),
         y="% Survival",
         x=paste0("Dose (", unique(data$unit), ")"))
  
  plot_hill = function(fits, colors,color2){ # define geoms for hill fx of each rep
    b = fits[[i]][1]
    c = fits[[i]][2]
    d = fits[[i]][3]
    f = fits[[i]][4]
    ecsurv = ((d-c)/(1+(f/f)^b) + c)
    return(
      list(
        stat_function(fun=function(x){((d-c)/(1+(x/f)^b) + c)},geom="line", col=colors[i]), #plot fitted eq for each rep
        geom_point(aes(x=f, y=ecsurv), col=colors2[i],shape=4, size=3), #plot points: EC50x is darker, IC50* is lighter
        geom_point(aes(x=as.numeric(temp_ec50[i,4]),y=0.5),col=colors2[i],shape=8, size=3)
      )
    )
  }
  plot_list = list()
  for(i in 1:n_reps){ #add the rep hill fxs to the plot
    plot_list = append(plot_list, plot_hill(fits,colors,colors2))
  }
  
  p + plot_list

  ggsave(here("Plots", "VDC-EC Response", toupper(cycle),
              paste0(toupper(cycle), "_", er, "_", tolower(drug),"_drc.png")),
         width=8, height=6)
  
  
  # result = list(temp_ec50, fits)
  
  return(temp_ec50)
}
