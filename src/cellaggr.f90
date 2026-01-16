SUBROUTINE cellaggr
   
    ! Computes cell–cell aggregation interaction forces based on vertex-vertex distance. 
    ! center-to-center and vertex-to-vertex distance criteria. 
  
    INCLUDE 'param_com.com'
    INCLUDE 'param_out.com'
    INCLUDE 'param_lg_out.com'
    INCLUDE 'GN_Variables_s.com'
    INCLUDE 'PB_Variables.com'
    INCLUDE 'timers.com'

    integer n, i, n1, j                     
    real xctr_o, yctr_o, zctr_o             
    real centrx(Ncell), centry(Ncell), centrz(Ncell)      ! Cell centroids
    real dcritical, ccdist                                ! Center-to-center distance and cutoff
    integer pairfirst(Ncell), pairsecond(Ncell), counter  ! Cell pair 
    real ro, r_vert, R_critical, beta, alpha_aggr         ! Interaction forces params
    real F_aggr_temp(Ncell, Nc)                           ! store forces


    beta        = 40.0            !scaling parameter for force magnitude
    r_vert      = 0.0             
    ro          = 6.0*pi/120.0    !Reference distance for repulsive force activation
    R_critical  = 10.0*pi/120.0   !vertex-to-vertex cutoff for attractive interactions
    dcritical   = 4.209           !center-to-center cutoff for cell pair consideration
    alpha_aggr  = 1.0


    do n = 1, Ncell
        do i = 1, Nc
            F_aggr(n,i)      = 0.0
            F_aggr_temp(n,i) = 0.0
        enddo
    enddo

 
    do n = 1, Ncell
        pairfirst(n)  = 0
        pairsecond(n) = 0
    enddo

   
    ! Compute centroids 

    do n = 1, Nrbc_act
        xctr_o = 0.0
        yctr_o = 0.0
        zctr_o = 0.0

        do i = 1, nc
            xctr_o = xctr_o + xcp(n,i)
            yctr_o = yctr_o + yc(n,i)
            zctr_o = zctr_o + zcp(n,i)
        enddo

        centrx(n) = xctr_o / nc
        centry(n) = yctr_o / nc
        centrz(n) = zctr_o / nc
    enddo

    counter = 0

    ! For each pair of cells check center-to-center distance and if within evaluate vertex-vertex interaction. 

    DO n = 1, Nrbc_act
        DO n1 = 1, Nrbc_act
            IF (n .ne. n1) THEN

                ! center-to-center distance 
                ccdist = sqrt((centrx(n)-centrx(n1))**2 + &
                              (centry(n)-centry(n1))**2 + &
                              (centrz(n)-centrz(n1))**2)

              
                IF (ccdist .le. dcritical) THEN
                    write(79,*) 'cells pair =', n, n1, 'ccdist=', ccdist
                    counter = counter + 1

                    ! loop over vertex pairs
                    DO i = 1, nc
                        DO j = 1, nc

                            ! vertex-to-vertex distance
                            r_vert = sqrt((xc(n,i)-xc(n1,j))**2 + &
                                          (yc(n,i)-yc(n1,j))**2 + &
                                          (zc(n,i)-zc(n1,j))**2)

                            ! interaction forces 
                            IF (r_vert .le. R_critical) THEN

                                ! Nonlinear aggregation force model
                                F_aggr_temp(n,i) = exp(2*beta*ro*(1-r_vert/ro)) - &
                                                   exp(beta*ro*(1-r_vert/ro))

                                ! Retain maximum interaction magnitude per vertex
                                IF (abs(F_aggr_temp(n,i)) >= abs(F_aggr(n,i))) THEN
                                    F_aggr(n,i) = F_aggr_temp(n,i)
                                ENDIF
                            ENDIF

                        ENDDO
                    ENDDO
                ENDIF
            ENDIF
        ENDDO
    ENDDO

    RETURN
END SUBROUTINE cellaggr
