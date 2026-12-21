
calc.beta.noadapt <- function(prj.b,climtas,loggdppc,MMT,tas){
  # Initialize range from MMT to climtas for clipping
  if(MMT<tas){temps.range <- seq(MMT,tas,0.1)}else{temps.range <- seq(MMT,tas,-0.1)}
  
  # Calculate (shifted) curve over range
  Mort.b <- prj.b[1]*(temps.range-MMT) + loggdppc*prj.b[5]*(temps.range-MMT) + climtas*prj.b[9]*(temps.range-MMT) +
    prj.b[2] * (temps.range^2-MMT^2) + loggdppc*prj.b[6]*(temps.range^2-MMT^2) + climtas*prj.b[10]*(temps.range^2-MMT^2) +
    prj.b[3] * (temps.range^3-MMT^3) + loggdppc*prj.b[7]*(temps.range^3-MMT^3) + climtas*prj.b[11]*(temps.range^3-MMT^3) +
    prj.b[4] * (temps.range^4-MMT^4) + loggdppc*prj.b[8]*(temps.range^4-MMT^4) + climtas*prj.b[12]*(temps.range^4-MMT^4)
  
  # Clip curve around MMT
  Mort.b <- cummax(Mort.b)
  # Return coefficient
  return(tail(Mort.b,1))
}

calc.beta.adapt <- function(prj.b,climtas,loggdppc,loggdppc.basline,MMT,tas){
  # Initialize range from MMT to climtas for clipping
  if(MMT<tas){temps.range <- seq(MMT,tas,0.1)}else{temps.range <- seq(MMT,tas,-0.1)}
  
  # Calculate (shifted) curve over range
  Mort.b <- prj.b[1]*(temps.range-MMT) + loggdppc*prj.b[5]*(temps.range-MMT) + climtas*prj.b[9]*(temps.range-MMT) +
    prj.b[2] * (temps.range^2-MMT^2) + loggdppc*prj.b[6]*(temps.range^2-MMT^2) + climtas*prj.b[10]*(temps.range^2-MMT^2) +
    prj.b[3] * (temps.range^3-MMT^3) + loggdppc*prj.b[7]*(temps.range^3-MMT^3) + climtas*prj.b[11]*(temps.range^3-MMT^3) +
    prj.b[4] * (temps.range^4-MMT^4) + loggdppc*prj.b[8]*(temps.range^4-MMT^4) + climtas*prj.b[12]*(temps.range^4-MMT^4)
  
  # Calculate (shifted) curve over range without income adaptation
  Mort.b.baseline <- prj.b[1]*(temps.range-MMT) + loggdppc.basline*prj.b[5]*(temps.range-MMT) + climtas*prj.b[9]*(temps.range-MMT) +
    prj.b[2] * (temps.range^2-MMT^2) + loggdppc.basline*prj.b[6]*(temps.range^2-MMT^2) + climtas*prj.b[10]*(temps.range^2-MMT^2) +
    prj.b[3] * (temps.range^3-MMT^3) + loggdppc.basline*prj.b[7]*(temps.range^3-MMT^3) + climtas*prj.b[11]*(temps.range^3-MMT^3) +
    prj.b[4] * (temps.range^4-MMT^4) + loggdppc.basline*prj.b[8]*(temps.range^4-MMT^4) + climtas*prj.b[12]*(temps.range^4-MMT^4)
  
  # Goodmoney clipping
  Mort.b <- pmin(Mort.b, Mort.b.baseline)
  # Clip curve around MMT
  Mort.b <- cummax(Mort.b)
  # Return coefficient
  return(tail(Mort.b,1))
}

calc.beta.climtaseffect <- function(prj.b,climtas,MMT,tas){
  # Initialize range from MMT to climtas for clipping
  if(MMT<tas){temps.range <- seq(MMT,tas,0.1)}else{temps.range <- seq(MMT,tas,-0.1)}
  
  # Calculate (shifted) curve over range
  Mort.b <- prj.b[9]*(temps.range-MMT) +
    prj.b[10]*(temps.range^2-MMT^2) +
    prj.b[11]*(temps.range^3-MMT^3) +
    prj.b[12]*(temps.range^4-MMT^4)
  
  # Clip curve around MMT
  Mort.b <- cummax(Mort.b)
  # Return coefficient
  return(tail(Mort.b,1))
}

calc.beta.curve.noadapt <- function(prj.b,climtas,loggdppc,MMT,temps.range){
  # Initialize range from MMT to climtas for clipping
  temps.range.1 <- array(temps.range,dim=c(length(temps.range),3))-t(array(MMT,dim=c(3,length(temps.range))))
  temps.range.2 <- array(temps.range,dim=c(length(temps.range),3))^2-t(array(MMT,dim=c(3,length(temps.range))))^2
  temps.range.3 <- array(temps.range,dim=c(length(temps.range),3))^3-t(array(MMT,dim=c(3,length(temps.range))))^3
  temps.range.4 <- array(temps.range,dim=c(length(temps.range),3))^4-t(array(MMT,dim=c(3,length(temps.range))))^4
  prj.b <- t(array(prj.b,dim=c(36,length(temps.range))))
  loggdppc <- array(loggdppc,dim=dim(temps.range.1))
  climtas <- array(climtas,dim=dim(temps.range.1))
  
  # Calculate (shifted) curve over range
  Mort.b <- prj.b[,c(1:3)]*temps.range.1 + loggdppc*prj.b[,12+c(1:3)]*temps.range.1 + climtas*prj.b[,24+c(1:3)]*temps.range.1 +
    prj.b[,3+c(1:3)]*temps.range.2 + loggdppc*prj.b[,15+c(1:3)]*temps.range.2 + climtas*prj.b[,27+c(1:3)]*temps.range.2 +
    prj.b[,6+c(1:3)]*temps.range.3 + loggdppc*prj.b[,18+c(1:3)]*temps.range.3 + climtas*prj.b[,30+c(1:3)]*temps.range.3 +
    prj.b[,9+c(1:3)]*temps.range.4 + loggdppc*prj.b[,21+c(1:3)]*temps.range.4 + climtas*prj.b[,33+c(1:3)]*temps.range.4
  
  # Clip curve around MMT
  Mort.b[temps.range >= MMT[1],1] <- cummax(Mort.b[temps.range >= MMT[1],1])
  Mort.b[temps.range <= MMT[1],1] <- rev(cummax(rev(Mort.b[temps.range <= MMT[1],1])))
  
  Mort.b[temps.range >= MMT[2],2] <- cummax(Mort.b[temps.range >= MMT[2],2])
  Mort.b[temps.range <= MMT[2],2] <- rev(cummax(rev(Mort.b[temps.range <= MMT[2],2])))
  
  Mort.b[temps.range >= MMT[3],3] <- cummax(Mort.b[temps.range >= MMT[3],3])
  Mort.b[temps.range <= MMT[3],3] <- rev(cummax(rev(Mort.b[temps.range <= MMT[3],3])))
  
  dimnames(Mort.b) <- list(as.character(round(temps.range,1)),names(MMT))
  # Return coefficient
  return(Mort.b)
}

calc.beta.curve.adapt <- function(prj.b,climtas,loggdppc,loggdppc.basline,MMT,temps.range){
  # Initialize range from MMT to climtas for clipping
  temps.range.1 <- array(temps.range,dim=c(length(temps.range),3))-t(array(MMT,dim=c(3,length(temps.range))))
  temps.range.2 <- array(temps.range,dim=c(length(temps.range),3))^2-t(array(MMT,dim=c(3,length(temps.range))))^2
  temps.range.3 <- array(temps.range,dim=c(length(temps.range),3))^3-t(array(MMT,dim=c(3,length(temps.range))))^3
  temps.range.4 <- array(temps.range,dim=c(length(temps.range),3))^4-t(array(MMT,dim=c(3,length(temps.range))))^4
  prj.b <- t(array(prj.b,dim=c(36,length(temps.range))))
  loggdppc <- array(loggdppc,dim=dim(temps.range.1))
  climtas <- array(climtas,dim=dim(temps.range.1))
  
  # Calculate (shifted) curve over range
  Mort.b <- prj.b[,c(1:3)]*temps.range.1 + loggdppc*prj.b[,12+c(1:3)]*temps.range.1 + climtas*prj.b[,24+c(1:3)]*temps.range.1 +
    prj.b[,3+c(1:3)]*temps.range.2 + loggdppc*prj.b[,15+c(1:3)]*temps.range.2 + climtas*prj.b[,27+c(1:3)]*temps.range.2 +
    prj.b[,6+c(1:3)]*temps.range.3 + loggdppc*prj.b[,18+c(1:3)]*temps.range.3 + climtas*prj.b[,30+c(1:3)]*temps.range.3 +
    prj.b[,9+c(1:3)]*temps.range.4 + loggdppc*prj.b[,21+c(1:3)]*temps.range.4 + climtas*prj.b[,33+c(1:3)]*temps.range.4
  
  
  # Calculate (shifted) curve over range without income adaptation
  Mort.b.baseline <- prj.b[,c(1:3)]*temps.range.1 + loggdppc.basline*prj.b[,12+c(1:3)]*temps.range.1 + climtas*prj.b[,24+c(1:3)]*temps.range.1 +
    prj.b[,3+c(1:3)]*temps.range.2 + loggdppc.basline*prj.b[,15+c(1:3)]*temps.range.2 + climtas*prj.b[,27+c(1:3)]*temps.range.2 +
    prj.b[,6+c(1:3)]*temps.range.3 + loggdppc.basline*prj.b[,18+c(1:3)]*temps.range.3 + climtas*prj.b[,30+c(1:3)]*temps.range.3 +
    prj.b[,9+c(1:3)]*temps.range.4 + loggdppc.basline*prj.b[,21+c(1:3)]*temps.range.4 + climtas*prj.b[,33+c(1:3)]*temps.range.4
  
  # Goodmoney clipping
  Mort.b <- pmin(Mort.b,Mort.b.baseline)
  # Clip curve around MMT
  Mort.b[temps.range >= MMT[1],1] <- cummax(Mort.b[temps.range >= MMT[1],1])
  Mort.b[temps.range <= MMT[1],1] <- rev(cummax(rev(Mort.b[temps.range <= MMT[1],1])))
  
  Mort.b[temps.range >= MMT[2],2] <- cummax(Mort.b[temps.range >= MMT[2],2])
  Mort.b[temps.range <= MMT[2],2] <- rev(cummax(rev(Mort.b[temps.range <= MMT[2],2])))
  
  Mort.b[temps.range >= MMT[3],3] <- cummax(Mort.b[temps.range >= MMT[3],3])
  Mort.b[temps.range <= MMT[3],3] <- rev(cummax(rev(Mort.b[temps.range <= MMT[3],3])))
  
  dimnames(Mort.b) <- list(as.character(round(temps.range,1)),names(MMT))
  # Return coefficient
  return(Mort.b)
}

calc.beta.curve.climtaseffect <- function(prj.b,climtas,loggdppc.basline,MMT,temps.range){
  # Initialize range from MMT to climtas for clipping
  temps.range.1 <- array(temps.range,dim=c(length(temps.range),3))-t(array(MMT,dim=c(3,length(temps.range))))
  temps.range.2 <- array(temps.range,dim=c(length(temps.range),3))^2-t(array(MMT,dim=c(3,length(temps.range))))^2
  temps.range.3 <- array(temps.range,dim=c(length(temps.range),3))^3-t(array(MMT,dim=c(3,length(temps.range))))^3
  temps.range.4 <- array(temps.range,dim=c(length(temps.range),3))^4-t(array(MMT,dim=c(3,length(temps.range))))^4
  prj.b <- t(array(prj.b,dim=c(36,length(temps.range))))
  
  # Calculate (shifted) curve over range
  Mort.b <- prj.b[,24+c(1:3)]*temps.range.1 +
    prj.b[,27+c(1:3)]*temps.range.2 +
    prj.b[,30+c(1:3)]*temps.range.3 +
    prj.b[,33+c(1:3)]*temps.range.4
  
  # Clip curve around MMT
  Mort.b[temps.range >= MMT[1],1] <- cummax(Mort.b[temps.range >= MMT[1],1])
  Mort.b[temps.range <= MMT[1],1] <- rev(cummax(rev(Mort.b[temps.range <= MMT[1],1])))
  
  Mort.b[temps.range >= MMT[2],2] <- cummax(Mort.b[temps.range >= MMT[2],2])
  Mort.b[temps.range <= MMT[2],2] <- rev(cummax(rev(Mort.b[temps.range <= MMT[2],2])))
  
  Mort.b[temps.range >= MMT[3],3] <- cummax(Mort.b[temps.range >= MMT[3],3])
  Mort.b[temps.range <= MMT[3],3] <- rev(cummax(rev(Mort.b[temps.range <= MMT[3],3])))
  
  dimnames(Mort.b) <- list(as.character(round(temps.range,1)),names(MMT))
  # Return coefficient
  return(Mort.b)
}
