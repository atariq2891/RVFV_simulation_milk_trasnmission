library(tidyverse)

# Setting up a population
farms <- data.frame(
  farm = seq(1:1000),
  cows = rbinom(1000,15,3/5)
)
farms$people <- pmax(1, rpois(n = nrow(farms), lambda = 4 + 0.05 * farms$cows))
farms$prev_cow <- sapply(farms$cows,rbinom,n = 1, prob = 2/100) 
farms$prev_humans <- sapply(farms$people,rbinom,n = 1, prob = 1/100) 
farms$n_vectors <- sapply(farms$people+farms$cows, vectorsPop)
farms <- farms %>% mutate(inf_vectors = steady_prev(Nm = n_vectors, Nh = people,
                                                    Ih = prev_humans, 23.42), 
                          recover_hum = 0, recover_cow = 0,
                          people = ifelse(people == 0, cows+3, people)) 
farms$inf_vectors <- round(farms$inf_vectors)
farms$inf_vectors[is.na(farms$inf_vectors)]<-0
## Climate data
weather <- read.csv(".csv")
library(lubridate)
weather$date<-parse_date_time(weather$date_collected, orders = c("mdy", "dmy"))
 as.Date(weather$date)
 str(weather$date)

 farms2 <- farms

results <- data.frame(matrix(nrow = 0, ncol = 4))
colnames(results) <- c("Date","milk_inf","vector_inf","vector_cow_inf")
total_vectors <- c()


for(r in 1:nrow(weather)){
  infections_milk <- c() # event of human infection by milk
  infs_h_v <- c() # event of human infection by mosquito
  infs_c_v <- c() # event of cow infection by mosquito

  temp <- weather$temp_mean_hobo[r]
  for(f in 1:nrow(farms2)){
    farm <- farms2[f,]
    ## quantifying infections by milk on a daily basis
    
   
    if(farm$prev_cow == 0){
      infections_milk[f] <- 0
    }else{
      drinks1 <- rbinom(1,farm$people,0.8)
      drinks <- ifelse(drinks1 > 34,34,drinks1)
      
      if(drinks == 0){ ##add that drinks == 0 guard
        infections_milk[f] <- 0
      }else{
        sel_cows <- rgeom(1,1-(1/(80/drinks)))+1
        n_drink_cows <- if(sel_cows >= (farm$prev_cow + farm$cows + farm$recover_cow)){
          (farm$prev_cow + farm$cows)-1
        }else{sel_cows}
        inf_milk0 <- rhyper(1,farm$prev_cow,farm$cows+farm$recover_cow,n_drink_cows)
        inf_milk_con <- rbinom(1,inf_milk0,0.4)  # lowered from 0.4, below vector pathway's 0.28
        infections_milk[f] <- inf_milk_con
      }
    }
    
    ### updating infections status and populations
   
    new_pop <- round(fec_aegypti(temp,farm$n_vectors))+farm$n_vectors
    farms2$n_vectors[f] <- new_pop
    rdie <- u_aegypti(temp) ## A change
    pdie <- 1-exp(-rdie)
    deaths <- rbinom(1,farm$n_vectors,pdie)
    if(deaths > 0 & farm$inf_vectors > 0){
      non_inf <- ifelse(farm$n_vectors - farm$inf_vectors < 0, 0, farm$n_vectors - farm$inf_vectors)
      inf_deaths <- rhyper(1,farm$inf_vectors,non_inf,deaths)
    } else {inf_deaths <- 0}
    farms2$n_vectors[f] <- farm$n_vectors-deaths
    farm$n_vectors <- farms2$n_vectors[f]
    farms2$inf_vectors[f] <- ifelse(farm$inf_vectors-inf_deaths < 0,0, farm$inf_vectors-inf_deaths)
    farm$inf_vectors <- farms2$inf_vectors[f]
    if(farm$prev_humans > 0){
      recovered <- rbinom(1,farm$prev_humans,1/7) 
      farms2$prev_humans[f] <- farm$prev_humans - recovered
      farm$prev_humans <- farm$prev_humans - recovered
      farms2$recover_hum[f] <- farm$recover_hum + recovered
      farm$recover_hum <- farm$recover_hum + recovered
    }
    
    if(farm$recover_hum > 0){
      back_susc <- rbinom(1,farm$recover_hum,1/(360*5)) 
      farms2$recover_hum[f] <- farm$recover_hum - back_susc
      farm$recover_hum <- farm$recover_hum - back_susc
      farms2$people[f] <- farm$people + back_susc
      farm$people <- farm$people + back_susc
    }
    
    # Updating cows
    if(farm$prev_cow > 0){
      recovered_c <- rbinom(1,farm$prev_cow,1/5)
      farms2$recover_cow[f] <- farm$recover_cow + recovered_c
      farm$recover_cow <- farms2$recover_cow[f]
      farms2$prev_cow[f] <- ifelse(farm$prev_cow - recovered_c < 0,0,farm$prev_cow - recovered_c)
      farm$prev_cow <- farms2$prev_cow[f]
    }
    if(farm$recover_cow > 0){
      back_susc_c <- rbinom(1,farm$recover_cow,1/(360*5)) 
      farms2$recover_cow[f] <- farm$recover_cow - back_susc_c
      farm$recover_cow <- farm$recover_cow - back_susc_c
      farms2$cows[f] <- farm$cows + back_susc_c
      farm$cows <- farm$cows + back_susc_c
    }
    
    pbite <- a_aegypti(temp) 
    n_bite <- rbinom(1,farm$n_vectors,pbite)
    
    ## infections of mosquitoes
    if(farm$prev_humans > 0 | farm$prev_cow > 0){
      if(n_bite > 0){
        infs_hosts <- farm$prev_cow 
        noninf_h <- farm$cows + farm$recover_cow
        new_m_inf <- if(n_bite > (infs_hosts+noninf_h)){
          rhyper(1,infs_hosts,noninf_h,(infs_hosts+noninf_h))
        } else {
          rhyper(1,infs_hosts,noninf_h,n_bite)
        }
        farms2$n_vectors[f] <- farm$n_vectors-new_m_inf
        farm$n_vectors <- farm$n_vectors-new_m_inf
        farms2$inf_vectors[f] <- farm$inf_vectors+new_m_inf
        farm$inf_vectors <- farm$inf_vectors+new_m_inf
      }
    }
    ## infections of hosts by mosquitoes
    if(farm$inf_vectors > 0){
      bite_inf <- rbinom(1,farm$inf_vectors,pbite) 
      if(bite_inf > 0){
        bites_cow <- farm$cows+farm$prev_cow+farm$recover_cow
        prop_cows <- bites_cow/(bites_cow+farm$people+farm$prev_humans+farm$recover_hum)
        bite_inf_cow <- round(bite_inf*prop_cows) 
        if(bite_inf_cow > bites_cow){
          cow_inf_b <- rhyper(1,farm$cows,farm$prev_cow+farm$recover_cow,bites_cow)
        }else{
          cow_inf_b <- rhyper(1,farm$cows,farm$prev_cow+farm$recover_cow,bite_inf_cow)
        }
        
        transm_prob <- prob_v_h(temp)  
        
        cow_inf <- rbinom(1, cow_inf_b, transm_prob)          
       
        farms2$cows[f] <- ifelse((farm$cows-cow_inf)<0,0,farm$cows-cow_inf)
        farm$cows <- ifelse((farm$cows-cow_inf)<0,0,farm$cows-cow_inf)
        farms2$prev_cow[f] <- farm$prev_cow + cow_inf
        farm$prev_cow <- farms2$prev_cow[f]
        infs_c_v[f] <- cow_inf
        bite_inf2 <- bite_inf - bite_inf_cow
        if(bite_inf2 > 0){
          if(bite_inf2 > (farm$people+farm$prev_humans+farm$recover_hum)){
            human_inf_b <- rhyper(1,farm$people,farm$prev_humans+farm$recover_hum,(farm$people+farm$prev_humans+farm$recover_hum))
          } else {
            human_inf_b <- rhyper(1,farm$people,farm$prev_humans+farm$recover_hum,bite_inf2)
          }  
          
          human_inf <- rbinom(1, human_inf_b, transm_prob * 0.28) 
          
          farms2$people[f] <- ifelse((farm$people-human_inf)<0,0,farm$people-human_inf)
          farm$people <- ifelse((farm$people-human_inf)<0,0,farm$people-human_inf)
          farms2$prev_humans[f] <- farm$prev_humans + human_inf
          farm$prev_humans <- farm$prev_humans + human_inf
          infs_h_v[f] <- human_inf
        }
      }
    } else {
      infs_h_v[f] <- 0
      infs_c_v[f] <- 0
    }
  }
  transient_df <- data.frame(Date = weather$date[r],
                             milk_inf = sum(infections_milk),
                             vector_inf = sum(infs_h_v, na.rm = TRUE),
                             vector_cow_inf = sum(infs_c_v, na.rm = TRUE))
  results <- rbind(results,transient_df)
  total_vectors[r] <- sum(farms2$n_vectors)
}


###################################################################################
