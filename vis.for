      SUBROUTINE UMAT(STRESS,STATEV,DDSDDE,SSE,SPD,SCD,
     1 RPL,DDSDDT,DRPLDE,DRPLDT,
     2 STRAN,DSTRAN,TIME,DTIME,TEMP,DTEMP,PREDEF,DPRED,CMNAME,
     3 NDI,NSHR,NTENS,NSTATV,PROPS,NPROPS,COORDS,DROT,PNEWDT,
     4 CELENT,DFGRD0,DFGRD1,NOEL,NPT,LAYER,KSPT,JSTEP,KINC)

      INCLUDE 'ABA_PARAM.INC'
      
      CHARACTER*80 CMNAME
      DIMENSION STRESS(NTENS),STATEV(NSTATV),
     1 DDSDDE(NTENS,NTENS),DDSDDT(NTENS),DRPLDE(NTENS),
     2 STRAN(NTENS),DSTRAN(NTENS),TIME(2),PREDEF(1),DPRED(1),
     3 PROPS(NPROPS),COORDS(3),DROT(3,3),DFGRD0(3,3),DFGRD1(3,3),
     4 JSTEP(4)
      DIMENSION DSTRES(6),D(3,3)
C ----------------------------------------------------------------------
C  PROPS(1)=E1 , PROPS(2)=E2 , PROPS(3)=POISSON , PROPS(4)=VISCO
C ----------------------------------------------------------------------
      P1 = PROPS(3)/(1.0D0+PROPS(3)) / (1.0D0-2.0D0*PROPS(3)) *
     1     PROPS(1)*PROPS(2)/(PROPS(1)+PROPS(2))
      P2 = PROPS(3)/(1.0D0+PROPS(3)) / 2.0D0*PROPS(1)*PROPS(2) /
     1     (PROPS(1)+PROPS(2))
      P3 = PROPS(3)/(1.0D0+PROPS(3)) / (1.0D0-2.0D0*PROPS(3)) *
     1     PROPS(4)*PROPS(1)/(PROPS(1)+PROPS(2))
      P4 = PROPS(3)/(1.0D0+PROPS(3)) / 2.0D0*PROPS(1)*PROPS(4) /
     1     (PROPS(1)+PROPS(2))
      P5 = PROPS(4)/(PROPS(1)+PROPS(2))
C ----------------------------------------------------------------------
C  VOLUMETRIC & DEVIATORIC STRAIN INCREMENTS
C ----------------------------------------------------------------------
      EV  = 0.0D0
      DEV = 0.0D0
      DO K1 = 1, NDI
         EV  = EV  + STRAN (K1)
         DEV = DEV + DSTRAN(K1)
      END DO
C ----------------------------------------------------------------------
C  更新正应力
C ----------------------------------------------------------------------
      TERM1  = 0.5D0*DTIME + P5
      TERM11 = 1.0D0/TERM1
      TERM2  = (0.5D0*DTIME*P1 + P3)*TERM11*DEV
      TERM3  = (DTIME*P2 + 2.0D0*P4)*TERM11

      DO K1 = 1, NDI
         DSTRES(K1) = TERM2 + TERM3*DSTRAN(K1) +
     1                DTIME*TERM11*(P1*EV +
     2                2.0D0*P2*STRAN(K1) - STRESS(K1))
         STRESS(K1) = STRESS(K1) + DSTRES(K1)
      END DO
C ----------------------------------------------------------------------
C  更新剪应力
C ----------------------------------------------------------------------
      TERM2 = (0.5D0*DTIME*P2 + P4)*TERM11
      I1 = NDI
      DO K1 = 1, NSHR
         I1 = I1 + 1
         DSTRES(I1) = TERM2*DSTRAN(I1) +
     &                DTIME*TERM11*(P2*STRAN(I1) - STRESS(I1))
         STRESS(I1) = STRESS(I1) + DSTRES(I1)
      END DO
C ----------------------------------------------------------------------
C  建立雅各比矩阵
C ----------------------------------------------------------------------
      TERM2 = (DTIME*(0.5D0*P1 + P2) + P3 + 2.0D0*P4)*TERM11
      TERM3 = (0.5D0*DTIME*P1 + P3)*TERM11
      DO K1 = 1, NTENS
          DO K2 = 1, NTENS
              DDSDDE(K2,K1) = 0
          END DO
      END DO
      DO K1 = 1, NDI
         DDSDDE(K1,K1) = TERM2
      END DO
      DO K1 = 2, NDI
         N2 = K1 - 1
         DO K2 = 1, N2
            DDSDDE(K2,K1) = TERM3
            DDSDDE(K1,K2) = TERM3
         END DO
      END DO
      TERM2 = (0.5D0*DTIME*P2 + P4)*TERM11
      I1 = NDI
      DO K1 = 1, NSHR
         I1 = I1 + 1
         DDSDDE(I1,I1) = TERM2
      END DO

C ----------------------------------------------------------------------
C  总比能量改变
C ----------------------------------------------------------------------
      TDE = 0.0D0
      DO K1 = 1, NTENS
         TDE = TDE + (STRESS(K1) - 0.5D0*DSTRES(K1)) * DSTRAN(K1)
      END DO

C ----------------------------------------------------------------------
C  比弹性能改变
C ----------------------------------------------------------------------
      TERM1 = P1 + 2.0D0*P2
      D(:,:) = 0.0D0
      DO K1 = 1, NDI
         D(K1,K1) = TERM1
      END DO
      DO K1 = 2, NDI
         N2 = K1 - 1
         DO K2 = 1, N2
            D(K1,K2) = P1
            D(K2,K1) = P1
         END DO
      END DO

      DEE = 0.0D0
      DO K1 = 1, NDI
         TERM1 = 0.0D0
         TERM2 = 0.0D0
         DO K2 = 1, NDI
            TERM1 = TERM1 + D(K2,K1)*STRAN (K2)
            TERM2 = TERM2 + D(K2,K1)*DSTRAN(K2)
         END DO
         DEE = DEE + (TERM1 + 0.5D0*TERM2)*DSTRAN(K1)
      END DO

      I1 = NDI
      DO K1 = 1, NSHR
         I1 = I1 + 1
         DEE = DEE + P2*(STRAN(I1) + 0.5D0*DSTRAN(I1))*DSTRAN(I1)
      END DO

C ----------------------------------------------------------------------
C  ACCUMULATE ENERGIES & RETURN
C ----------------------------------------------------------------------
      SSE = SSE + DEE
      SCD = SCD + TDE - DEE

      RETURN
      END
