      SUBROUTINE LAGRANGE_RMAT(NCH,NRAD,NBAS,RADIUS,HP,LVAL,LL1,
     X     COEF,ECM,BETA,FORMF,CLIST,NCLIST,NFLIST,SYMM,
     X     MR,CHNO,NL,NLO,NLN,NLC,MLT,MLM,CUTOFF,ICUTC,
     X     RMSOLVE,NRSEG,ETAC,RMAT,INFO)
      use parameters
      use rmat_solvers, only: solve_rmatrix
      implicit none
      integer NCH,NRAD,NBAS,LVAL(NCH)
      integer NCLIST(MAXCH,MAXCH),NFLIST(MAXCH,MAXCH,MCLIST)
      integer MR,CHNO(MFNL,6),NL,NLO,NLN,NLC,MLT,MLM,ICUTC
      integer RMSOLVE,NRSEG
      integer CUTOFF(NCH),INFO,C,D,I,J,K,IC,IFM,ND,ROW,COL,NRADL
      integer CSTART,DEND,MODE,EL,INL,ICHAN,NREF,NRF,MRF,MLTF
      integer MLMF,ICUTCF,GROUPMODE,GROUPD,GROUPC,ISOLV
      real*8 CVLO,CVHI
      logical R3WARN/.FALSE./
      integer, allocatable :: IPIV(:),NBAS0(:),NSTURM(:)
      real*8 RADIUS,HP(NCH),LL1(NCH),COEF(NCH),ECM(NCH),BETA
      real*8 ETAC(NCH)
      real*8 HPF(NCH)
      real*8, allocatable :: X(:),W(:),Z(:),DP(:),PHIS(:),DPHI(:,:)
      real*8 CKEF,VALR,SUMK,RR,ECM0(NCH)
      complex*16 FORMF(MAXM,MLOC),CLIST(MAXCH,MAXCH,MCLIST)
      complex*16 RMAT(NCH,NCH),CI,PHASE,VALUE
      complex*16, allocatable :: AMAT(:,:),RHS(:,:),VLOC(:,:,:)
      complex*16, allocatable :: RWORK(:,:),BZ(:)
      complex*16, allocatable :: AUX(:,:),A0(:,:,:),CORR(:,:)
      real*8, allocatable :: YBAS(:,:,:),BZERO(:,:),KK(:,:)
      real*8, allocatable :: ALPHA(:,:)
      integer CHNOTMP(MFNL,6),NCLIST0(MAXCH,MAXCH)
      integer, allocatable :: CUTOFFF(:)
      logical SYMM,NREV,GROUPREV,OTHREV,SAMEGROUP
      external ZGETRF,ZGETRS

      INFO=0
      IF(NBAS.LT.2.OR.NRAD.LT.4.OR.RADIUS.LE.0D0) THEN
         INFO=1
         RETURN
      ENDIF
      DO C=1,NCH
         IF(HP(C).LE.0D0.OR.
     X      (NRAD-1)*HP(C).LT.RADIUS*(1D0-1D-8)) THEN
            INFO=2
            RETURN
         ENDIF
         IF(NL.GT.0.AND.ABS((NRAD-1)*HP(C)-RADIUS).GT.
     X      1D-7*MAX(1D0,RADIUS)) THEN
            INFO=5
            RETURN
         ENDIF
      ENDDO

      IF(NRSEG.GT.0) THEN
C        Level 2: HPRMAT multi-interval engine (local potentials only,
C        enforced by the caller). NRSEG=1 allowed for equivalence tests.
         CALL LAGRANGE_ENGINE(NCH,NRAD,NBAS,RADIUS,HP,LVAL,COEF,ECM,
     X      FORMF,CLIST,NCLIST,NFLIST,SYMM,NRSEG,ETAC,RMSOLVE,
     X      RMAT,INFO)
         RETURN
      ENDIF
      ND=NCH*NBAS
      ALLOCATE(X(NBAS),W(NBAS),Z(NBAS),DP(NBAS),PHIS(NBAS))
      ALLOCATE(DPHI(NBAS,NBAS),AMAT(ND,ND),RHS(ND,NCH))
      ALLOCATE(IPIV(ND),VLOC(NBAS,NCH,NCH))
      IF(RMSOLVE.NE.0) ALLOCATE(RWORK(NCH,NCH),BZ(NBAS))
      IF(NL.GT.0) THEN
         ALLOCATE(AUX(ND,ND),A0(NBAS,NBAS,NCH))
         ALLOCATE(CORR(NBAS,NBAS))
         ALLOCATE(KK(ND,ND))
         NREF=2
         NRF=(NRAD-1)*NREF+1
         MRF=MR*NREF
         MLTF=MLT*NREF
         MLMF=(NLO-1)*MLTF+1
         ICUTCF=ICUTC*NREF
         ALLOCATE(YBAS(NRF,NCH,0:NBAS),BZERO(NRF,NCH))
         ALLOCATE(ALPHA(NCH,NBAS),NBAS0(NCH),NSTURM(NCH))
         ALLOCATE(CUTOFFF(NCH))
      ENDIF
      CALL LAGRANGE_GL(NBAS,X,W,Z,DP,INFO)
      IF(INFO.NE.0) GOTO 900

      DO I=1,NBAS
         PHIS(I)=1D0/(2D0*(1D0-X(I))*DP(I)*X(I)*
     X            SQRT(RADIUS*W(I)))
         DO K=1,NBAS
            IF(I.EQ.K) THEN
               VALR=2D0*Z(I)/(1D0-Z(I)*Z(I))
               DPHI(K,I)=(1D0/X(I)+X(K)*VALR/X(I))/
     X                    SQRT(RADIUS*W(I))
            ELSE
               VALR=2D0*DP(K)/((Z(K)-Z(I))*DP(I))
               DPHI(K,I)=X(K)*VALR/X(I)/
     X                    SQRT(RADIUS*W(I))
            ENDIF
         ENDDO
      ENDDO

C     Local form factors are sampled at the Gauss-Legendre mesh points.
      DO D=1,NCH
         CSTART=1
         IF(SYMM) CSTART=D
         DO C=CSTART,NCH
            DO K=1,NBAS
               VLOC(K,C,D)=(0D0,0D0)
               RR=RADIUS*X(K)
               DO IC=1,NCLIST(C,D)
                  IFM=NFLIST(C,D,IC)
                  IF(IFM.LT.1.OR.IFM.GT.MLOC) THEN
                     INFO=3
                     GOTO 900
                  ENDIF
                  CALL LAGRANGE_INTERP(NRAD,HP(C),RR,
     X                 FORMF(1,IFM),VALUE,INFO)
                  IF(INFO.NE.0) GOTO 900
                  VLOC(K,C,D)=VLOC(K,C,D)+
     X                 CLIST(C,D,IC)*VALUE
               ENDDO
            ENDDO
         ENDDO
      ENDDO

      AMAT=(0D0,0D0)
      CI=(0D0,1D0)
      DO C=1,NCH
         CKEF=-COEF(C)
         DO I=1,NBAS
            ROW=(C-1)*NBAS+I
            DO J=1,NBAS
               COL=(C-1)*NBAS+J
               SUMK=0D0
               DO K=1,NBAS
                  SUMK=SUMK+W(K)*DPHI(K,I)*DPHI(K,J)
               ENDDO
                  AMAT(ROW,COL)=CKEF*SUMK/RADIUS
               IF(I.EQ.J) AMAT(ROW,COL)=AMAT(ROW,COL)+
     X              CKEF*LL1(C)/
     X              (RADIUS*RADIUS*X(I)*X(I))-ECM(C)
            ENDDO
         ENDDO
      ENDDO

      DO C=1,NCH
         DEND=NCH
         IF(SYMM) DEND=C
         DO D=1,DEND
            PHASE=CI**(LVAL(C)-LVAL(D))
            DO I=1,NBAS
               ROW=(C-1)*NBAS+I
               COL=(D-1)*NBAS+I
               AMAT(ROW,COL)=AMAT(ROW,COL)+
     X              PHASE*VLOC(I,C,D)
               IF(SYMM.AND.C.NE.D)
     X              AMAT(COL,ROW)=AMAT(ROW,COL)
            ENDDO
         ENDDO
      ENDDO

      IF(NL.GT.0) THEN
         A0=(0D0,0D0)
         DO C=1,NCH
            DO I=1,NBAS
               ROW=(C-1)*NBAS+I
               DO J=1,NBAS
                  COL=(C-1)*NBAS+J
                  A0(I,J,C)=AMAT(ROW,COL)
                  AMAT(ROW,COL)=AMAT(ROW,COL)-
     X                 (-COEF(C))*BETA*PHIS(I)*PHIS(J)
               ENDDO
            ENDDO
         ENDDO
         ALPHA=0D0
         BZERO=0D0
         YBAS=0D0
         ECM0=0D0
         EL=1
         NCLIST0=0
         HPF=HP/DBLE(NREF)
         CUTOFFF=CUTOFF*NREF
         DO C=1,NCH
            NBAS0(C)=(C-1)*NBAS
            NSTURM(C)=NBAS
            DO I=1,NRF
               RR=(I-1)*HPF(C)
               CALL LAGRANGE_SAMPLE(NBAS,RADIUS,RR,X,W,Z,DP,
     X              YBAS(I,C,1:NBAS))
            ENDDO
         ENDDO

C        Assemble ordinary nonlocal kernels; leave NONO kernels as overlaps.
         CHNOTMP=CHNO
         CALL HEMATRIX(NCH,ALPHA,NSTURM,YBAS,BZERO,NRF,AUX,
     X        ND,ND,HPF,FORMF,CLIST,NCLIST0,NFLIST,0,LVAL,COEF,
     X        1,ECM0,NBAS0,NBAS,SYMM,.FALSE.,MRF,CHNOTMP,NL,NLO,
     X        NLN,NLC,MLTF,MLMF,CUTOFFF,ICUTCF,.TRUE.,KK,ND)
         AMAT=AMAT+AUX

         DO INL=1,NL
            MODE=MOD(CHNO(INL,3),10)
            IF(MODE.LE.1) THEN
               D=ABS(CHNO(INL,1))
               C=CHNO(INL,2)
               NREV=CHNO(INL,1).LT.0.OR.C.EQ.D
               SAMEGROUP=.FALSE.
               DO K=1,INL-1
                  ICHAN=MOD(CHNO(K,3),10)
                  GROUPD=ABS(CHNO(K,1))
                  GROUPC=CHNO(K,2)
                  GROUPREV=CHNO(K,1).LT.0.OR.
     X                     GROUPC.EQ.GROUPD
                  IF(ICHAN.EQ.MODE.AND.GROUPD.EQ.D.AND.
     X               GROUPC.EQ.C.AND.(GROUPREV.EQV.NREV))
     X               SAMEGROUP=.TRUE.
               ENDDO
               IF(SAMEGROUP) CYCLE
               GROUPMODE=MODE
               GROUPD=D
               GROUPC=C
               GROUPREV=NREV
               CHNOTMP=CHNO
               DO K=1,NL
                  ICHAN=MOD(CHNO(K,3),10)
                  IF(ICHAN.LE.1) THEN
                     D=ABS(CHNO(K,1))
                     C=CHNO(K,2)
                     OTHREV=CHNO(K,1).LT.0.OR.C.EQ.D
                     IF(ICHAN.NE.GROUPMODE.OR.D.NE.GROUPD.OR.
     X                  C.NE.GROUPC.OR.
     X                  (OTHREV.NEQV.GROUPREV))
     X                    CHNOTMP(K,3)=10*(CHNO(K,3)/10)+2
                  ENDIF
               ENDDO
               CALL HEMATRIX(NCH,ALPHA,NSTURM,YBAS,BZERO,NRF,
     X              AUX,ND,ND,HPF,FORMF,CLIST,NCLIST0,NFLIST,0,
     X              LVAL,COEF,1,ECM0,NBAS0,NBAS,SYMM,.FALSE.,MRF,
     X              CHNOTMP,NL,NLO,NLN,NLC,MLTF,MLMF,CUTOFFF,ICUTCF,
     X              .TRUE.,KK,ND)
               D=GROUPD
               C=GROUPC
               NREV=GROUPREV
               DO I=1,NBAS
                  DO J=1,NBAS
                     VALUE=(0D0,0D0)
                     DO K=1,NBAS
                        IF(MODE.EQ.0) THEN
                           VALUE=VALUE+A0(I,K,D)*
     X                         KK((D-1)*NBAS+K,(C-1)*NBAS+J)
                        ELSE
                           VALUE=VALUE+
     X                         KK((D-1)*NBAS+I,(C-1)*NBAS+K)*
     X                         A0(K,J,C)
                        ENDIF
                     ENDDO
                     CORR(I,J)=VALUE
                  ENDDO
               ENDDO
               DO I=1,NBAS
                  ROW=(D-1)*NBAS+I
                  DO J=1,NBAS
                     COL=(C-1)*NBAS+J
                     AMAT(ROW,COL)=AMAT(ROW,COL)+CORR(I,J)
                     IF(.NOT.NREV) AMAT(COL,ROW)=
     X                    AMAT(COL,ROW)+CORR(I,J)
                  ENDDO
               ENDDO
            ENDIF
         ENDDO
      ELSE
         DO C=1,NCH
            DO I=1,NBAS
               ROW=(C-1)*NBAS+I
               DO J=1,NBAS
                  COL=(C-1)*NBAS+J
                  AMAT(ROW,COL)=AMAT(ROW,COL)-
     X                 (-COEF(C))*BETA*PHIS(I)*PHIS(J)
               ENDDO
            ENDDO
         ENDDO
      ENDIF

      IF(RMSOLVE.EQ.0) THEN
C        Legacy path: bundled unblocked LAPACK 2.0 LU (ZGETRF+ZGETRS).
         NRADL=0
         RHS=(0D0,0D0)
         DO D=1,NCH
            DO I=1,NBAS
               ROW=(D-1)*NBAS+I
               RHS(ROW,D)=PHIS(I)
            ENDDO
         ENDDO
         CALL ZGETRF(ND,ND,AMAT,ND,IPIV,INFO)
         IF(INFO.NE.0) GOTO 900
         CALL ZGETRS('N',ND,NCH,AMAT,ND,IPIV,RHS,ND,INFO)
         IF(INFO.NE.0) GOTO 900

         RMAT=(0D0,0D0)
         DO C=1,NCH
            DO D=1,NCH
               VALUE=(0D0,0D0)
               DO I=1,NBAS
                  ROW=(C-1)*NBAS+I
                  VALUE=VALUE+PHIS(I)*RHS(ROW,D)
               ENDDO
               RMAT(C,D)=-COEF(D)*VALUE
            ENDDO
         ENDDO
      ELSE
C        HPRMAT solvers (Lei, CPC 2026; MIT): 1=dense ZGESV, 2=mixed
C        precision, 3=Woodbury-Schur, 4/5/6=GPU (CPU fallback in CPU build).
C        solve_rmatrix returns sum_I PHIS(I)*X(I,D); FRESCO needs -COEF(D).
         BZ=CMPLX(PHIS,0D0,KIND(1D0))
C        HPRMAT type 3 (Woodbury-Schur) assumes ONE kinetic block shared
C        by all channels and coupling blocks diagonal in the mesh index.
C        FRESCO scales the kinetic block by COEF(C) per channel (differs
C        between partitions, e.g. CRC decks) and nonlocal kernels (NL>0)
C        make off-diagonal blocks full. Fall back to dense type 1 then.
         ISOLV=RMSOLVE
         IF(RMSOLVE.EQ.3) THEN
            CVLO=MINVAL(COEF(1:NCH))
            CVHI=MAXVAL(COEF(1:NCH))
            IF(NL.GT.0.OR.ABS(CVHI-CVLO).GT.
     X         1D-10*MAX(1D0,ABS(CVLO),ABS(CVHI))) THEN
               ISOLV=1
               IF(.NOT.R3WARN) THEN
                  R3WARN=.TRUE.
                  write(6,*) ' rmsolve=3 precondition not met',
     X               ' (needs NL=0 and equal COEF):'
                  write(6,*) '  COEF min/max =',CVLO,CVHI,' NL =',NL
                  write(6,*) '  using dense HPRMAT solver instead'
               ENDIF
            ENDIF
         ENDIF
         CALL SOLVE_RMATRIX(AMAT,BZ,NCH,NBAS,1.0D0,RWORK,ISOLV)
         IF(ALL(RWORK.EQ.(0D0,0D0))) THEN
            INFO=6
            GOTO 900
         ENDIF
         DO C=1,NCH
            DO D=1,NCH
               RMAT(C,D)=-COEF(D)*RWORK(C,D)
            ENDDO
         ENDDO
      ENDIF
  900 IF(ALLOCATED(RWORK)) DEALLOCATE(RWORK,BZ)
      DEALLOCATE(X,W,Z,DP,PHIS,DPHI,AMAT,RHS,IPIV,VLOC)
      IF(NL.GT.0) DEALLOCATE(AUX,A0,CORR,KK,YBAS,BZERO,
     X                          ALPHA,NBAS0,NSTURM,CUTOFFF)
      RETURN
      END

      SUBROUTINE LAGRANGE_SAMPLE(N,RADIUS,R,X,W,Z,DP,VALUES)
      implicit none
      integer N,I
      real*8 RADIUS,R,X(N),W(N),Z(N),DP(N),VALUES(N)
      real*8 XX,ZZ,PN,DPN

      VALUES=0D0
      IF(R.LE.0D0.OR.R.GT.RADIUS*(1D0+1D-12)) RETURN
      XX=MIN(1D0,R/RADIUS)
      ZZ=2D0*XX-1D0
      CALL LAGRANGE_LEGENDRE(N,ZZ,PN,DPN)
      DO I=1,N
         IF(ABS(ZZ-Z(I)).LT.1D-12) THEN
            VALUES(I)=1D0/SQRT(RADIUS*W(I))
         ELSE
            VALUES(I)=XX*PN/(X(I)*(ZZ-Z(I))*DP(I)*
     X                    SQRT(RADIUS*W(I)))
         ENDIF
      ENDDO
      END

      SUBROUTINE LAGRANGE_GL(N,X,W,Z,DP,INFO)
      implicit none
      integer N,INFO,I,ITER
      real*8 X(N),W(N),Z(N),DP(N),P,DELTA,PI

      INFO=0
      PI=4D0*ATAN(1D0)
      DO I=1,N
         Z(I)=-COS(PI*(I-0.25D0)/(N+0.5D0))
         DO ITER=1,100
            CALL LAGRANGE_LEGENDRE(N,Z(I),P,DP(I))
            DELTA=P/DP(I)
            Z(I)=Z(I)-DELTA
            IF(ABS(DELTA).LT.2D-15) EXIT
         ENDDO
         IF(ITER.GT.100) THEN
            INFO=4
            RETURN
         ENDIF
         CALL LAGRANGE_LEGENDRE(N,Z(I),P,DP(I))
         X(I)=0.5D0*(Z(I)+1D0)
         W(I)=1D0/((1D0-Z(I)*Z(I))*DP(I)*DP(I))
      ENDDO
      END

      SUBROUTINE LAGRANGE_LEGENDRE(N,Z,PN,DPN)
      implicit none
      integer N,J
      real*8 Z,PN,DPN,P0,P1,P2

      P0=1D0
      IF(N.EQ.0) THEN
         PN=P0
         DPN=0D0
         RETURN
      ENDIF
      P1=Z
      DO J=2,N
         P2=((2D0*J-1D0)*Z*P1-(J-1D0)*P0)/J
         P0=P1
         P1=P2
      ENDDO
      PN=P1
      DPN=N*(Z*PN-P0)/(Z*Z-1D0)
      END

      SUBROUTINE LAGRANGE_INTERP(N,STEP,R,VALUES,VALUE,INFO)
      use parameters, only: MAXM
      implicit none
      integer N,INFO,I,J,ISTART
      real*8 STEP,R,RI,RM,FACTOR
      complex*16 VALUES(MAXM),VALUE

      INFO=0
      IF(N.LT.4.OR.STEP.LE.0D0) THEN
         INFO=2
         RETURN
      ENDIF
      ISTART=MAX(1,MIN(N-3,INT(R/STEP)))
      VALUE=(0D0,0D0)
      DO I=ISTART,ISTART+3
         RM=(I-1)*STEP
         FACTOR=1D0
         DO J=ISTART,ISTART+3
            IF(J.NE.I) THEN
               RI=(J-1)*STEP
               FACTOR=FACTOR*(R-RI)/(RM-RI)
            ENDIF
         ENDDO
         VALUE=VALUE+FACTOR*VALUES(I)
      ENDDO
      END

C     ------------------------------------------------------------------
C     Level 2: HPRMAT multi-interval Lagrange engine.
C     Splits [0,RADIUS] into NRSEG equal intervals of NR=NBAS/NRSEG
C     points, builds the divided (per-channel 1/hm) potential matrix
C     sampled on the multi-interval mesh, calls the HPRMAT engine
C     rmatrix_hp (Lei, CPC 2026) with natural boundary conditions
C     (lraw) and converts its dimensionless Rtilde(a) to the FRESCO
C     convention RMAT = RADIUS * Rtilde (checked vs the single-interval
C     path at NRSEG=1). Local potentials only; caller enforces NL=0
C     and BETA=0.
C     ------------------------------------------------------------------
      SUBROUTINE LAGRANGE_ENGINE(NCH,NRAD,NBAS,RADIUS,HP,LVAL,COEF,
     X     ECM,FORMF,CLIST,NCLIST,NFLIST,SYMM,NRSEG,ETAC,RMSOLVE,
     X     RMAT,INFO)
      use parameters
      implicit none
      integer NCH,NRAD,NBAS,NRSEG,RMSOLVE,INFO
      integer LVAL(NCH),NCLIST(MAXCH,MAXCH),C0,P,Q
      integer NFLIST(MAXCH,MAXCH,MCLIST)
      integer C,D,I,IR,IC,NR,ISOLV,NOPEN,IFM,NTMP(1)
      real*8 RADIUS,HP(NCH),COEF(NCH),ECM(NCH),ETAC(NCH),HM,PHR
      logical SYMM
      real*8, allocatable :: ZRMA(:),QK(:)
      complex*16 FORMF(MAXM,MLOC),CLIST(MAXCH,MAXCH,MCLIST)
      complex*16 RMAT(NCH,NCH),CI,PHASE,VALUE,VALUE2,SV
      complex*16, allocatable :: CPOT(:,:,:),VST(:,:,:),CU(:,:)
      complex*16, allocatable :: RW(:,:)
      complex*16 CFDUM(1,1,1),CPNLD(1,1,1)
      INFO=0
      IF(MOD(NBAS,NRSEG).NE.0) THEN
         INFO=7
         RETURN
      ENDIF
      NR=NBAS/NRSEG
      IF(NR.LT.4) THEN
         INFO=8
         RETURN
      ENDIF
      ALLOCATE(ZRMA(NBAS),QK(NCH))
      ALLOCATE(CPOT(NBAS,NCH,NCH),VST(NBAS,NCH,NCH))
      ALLOCATE(CU(NCH,NCH),RW(NCH,NCH))
      CALL RMAT_INI(NR,NRSEG,RADIUS,ZRMA)
C     Sample stored local form factors on the multi-interval mesh,
C     mirroring the single-interval VLOC loop (HP of the outer index).
      VST=(0D0,0D0)
      DO D=1,NCH
         C0=1
         IF(SYMM) C0=D
         DO C=C0,NCH
            DO IR=1,NBAS
               VALUE=(0D0,0D0)
               DO IC=1,NCLIST(C,D)
                  IFM=NFLIST(C,D,IC)
                  IF(IFM.LT.1.OR.IFM.GT.MLOC) THEN
                     INFO=3
                     GOTO 900
                  ENDIF
                  CALL LAGRANGE_INTERP(NRAD,HP(C),ZRMA(IR),
     X               FORMF(1,IFM),VALUE2,INFO)
                  IF(INFO.NE.0) GOTO 900
                  VALUE=VALUE+CLIST(C,D,IC)*VALUE2
               ENDDO
               VST(IR,C,D)=VALUE
            ENDDO
         ENDDO
      ENDDO
C     Divided-system coupling matrix: cpot = AMAT_F(c,d)/(-COEF(c)).
      CI=(0D0,1D0)
      CPOT=(0D0,0D0)
      DO C=1,NCH
         DO D=1,NCH
            IF(SYMM.AND.C.LT.D) THEN
               P=D
               Q=C
               PHASE=CI**(LVAL(D)-LVAL(C))
            ELSE
               P=C
               Q=D
               PHASE=CI**(LVAL(C)-LVAL(D))
            ENDIF
            DO IR=1,NBAS
               SV=VST(IR,P,Q)
               CPOT(IR,C,D)=PHASE*SV/(-COEF(C))
            ENDDO
         ENDDO
      ENDDO
      DO C=1,NCH
         HM=-COEF(C)
         IF(ECM(C).GT.0D0) THEN
            QK(C)=SQRT(ECM(C)/HM)
         ELSEIF(ECM(C).LT.0D0) THEN
            QK(C)=-SQRT(-ECM(C)/HM)
         ELSE
            QK(C)=1D-10
         ENDIF
      ENDDO
      ISOLV=RMSOLVE
      IF(ISOLV.LT.1) ISOLV=1
      NTMP(1)=1
      CFDUM=(0D0,0D0)
      CPNLD=(0D0,0D0)
      CALL RMATRIX_HP(NCH,LVAL,QK,ETAC,RADIUS,NR,NRSEG,CPOT,CU,
     X   NBAS,NCH,NOPEN,.FALSE.,CFDUM,1,1,1,NTMP,0,CPNLD,
     X   ISOLV,RW,.TRUE.)
      IF(ALL(RW.EQ.(0D0,0D0))) THEN
         INFO=6
      ELSE
         DO C=1,NCH
            DO D=1,NCH
               RMAT(C,D)=RADIUS*RW(C,D)
            ENDDO
         ENDDO
      ENDIF
  900 CONTINUE
      DEALLOCATE(ZRMA,QK,CPOT,VST,CU,RW)
      RETURN
      END
