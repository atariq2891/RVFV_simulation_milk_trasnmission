library(tidyverse)
library(poweRlaw)

vectorsPop <- function(n){
  
  probability <- pmin(1, (n + 20) / 100)
  positivity = rbinom(1,1,probability)
  if(positivity == 1){
    criaderos = rpldis(1,1,3.2,10)
    mosquitoes <- c()
    for(c in 1:criaderos){
      eggs <- round(rlnorm(1,3.61,0.76))
      p_eggs <- plnorm(eggs,3.61,0.76)
      mosquitoes[c] <- round(qlnorm(p_eggs,2.588756,0.9))
    }
    total_m <- sum(mosquitoes)
    return(total_m)
  } else {
    return(0)
  }
}

a_aegypti <- function(t){
  a <-2.02e-4*t*(t-13.35)*(40.08-t)^0.5
  return(a)
}

u_taen <- function(t){
  lf <- ifelse(t < 42.7,-2.02*t+85.9,0)
  return(1/lf)
}

u_aegypti <- function(t){
  if(t < 9.16){
    lf <- 1
  }else if(t > 37.73){
    lf <- 1
  }else{lf <- -1.48e-01*(t-9.16)*(t-37.73)}
  return(1/lf)
}

vector_comp <- function(t){
  bc <- -1.51e-03*(t - 7.1)*(t - 42.3)
  return(bc)
}

steady_prev <- function(Nm, Nh, Ih, temp){
  a_rate <- a_aegypti(temp)
  r <- a_rate/Nh
  u <- u_taen(temp)
  vm <- Nm*u
  b <- vector_comp(temp)
  prev <- (r*b*vm*Ih)/((r*b*Ih+u)*u)
  return(prev)
}

fec_aegypti <- function(t,n){
  bite <- a_aegypti(t)
  n_bite <- n*bite
  efd <- 8.16e-03*t*(t-14.7)*(34.4-t)^0.5
  eggs <- n_bite*efd
  pea <- -5.99e-03*(t-13.56)*(t-38.29)
  e_adult <- eggs*pea
  mdr <- 7.86e-05*t*(t-11.36)*(39.17-t)^0.5
  adults <- e_adult*mdr
  return(adults)
}

fec_aegypti2 <- function(t,n){
  efd <- 8.16e-03*t*(t-14.7)*(34.4-t)^0.5
  eggs <- n*efd
  pea <- -5.99e-03*(t-13.56)*(t-38.29)
  e_adult <- eggs*pea
  mdr <- 7.86e-05*t*(t-11.36)*(39.17-t)^0.5
  adults <- e_adult*mdr
  return(adults)
}


pdr_taen <- function(t){
  pdr <- 8.84e-05*t*(t-9.0)*(45.9-t)^0.5
  return(pdr)
}

prob_v_h <- function(t){
  if(t < 12.287 | t > 32.461){
    0
  }else{
    0.001044*t*(t-12.286)*sqrt(32.461-t)
  }
}




