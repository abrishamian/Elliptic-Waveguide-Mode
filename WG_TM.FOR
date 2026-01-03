C              ********************************************
C              *            IN THE NAME OF GOD            *
C              *             M.S.Abrishamian              *
C              *   K.N. Toosi University of Technology    *
C              *               Tehran - Iran              *
C              *             P.O.Box 16315-1355           *
C              *      Email: msabrish@eetd.kntu.ac.ir     *
C              ********************************************
c         ********************************************************
c         *          COMPUTATION OF CUTOFF FREQUENCY             *
c         *             IN ELLIPTIC WAVEGIUDE                    *
c         *          MODES (FINITE ELEMENT METHOD)                *
c         *                         1999                         *
c         ********************************************************
C***********************************************************************
	PROGRAM WAVEGUIDE
	USE MSIMSLMD         
C 	use numerical_libraries
	IMPLICIT NONE
	INTEGER MAX,IMAX
	PARAMETER (MAX=3000,IMAX=MAX/2)
	REAL C(IMAX,IMAX),T(IMAX,IMAX),AK2
	REAL X(MAX),Y(MAX),AREA,LAMBDA,CE(3,3)
	REAL P(3),Q(3),XL(3),YL(3),A,B,PI,FR,DPH
	INTEGER MC(3,MAX),LF(MAX),NC,MS(2,MAX)
	INTEGER I,J,K,L,M,N,IR,IC,NF,NS
	INTEGER ML(2,MAX),NL,NP
	INTEGER MB(MAX),NB
	COMPLEX*16 EVAL(MAX),EVEC(MAX,MAX)
	REAL*8 G(MAX,MAX)
	OPEN(2,FILE='S_TM.P')
	PI = ACOS(-1.)
C-----------------------------------------------------------------------
	A = 10.            !  LONG DIAMETER OF ELLIPTIC WAVEGUIDE [Cm]
	B = 6.614          !  SHORT ;   ;      ;          ;      [Cm]
      N = 10
	DPH = 30.
	CALL ELIPTIC(A,B,N,DPH,X,Y,NC,NP,MC)
	PRINT*,' NUMBER OF NODES  =', NP
	PRINT*,' NUMBER OF CELLS  =', NC

	CALL TRI2ML(MC,NC,ML,NL)
	PRINT*,' NUMBER OF LINES  =', NL

	CALL SIDE(NC,MC,ML,NL,MS,NS)
	PRINT*,' NUMBER OF SIDES  =', NS

	CALL BPOINT(NP,MS,ML,NL,MB,NB)
	PRINT*,' NUMBER OF NODE AT BOUNDARY=', NB
	PRINT*,' NUMBER OF FREE NODES =', NP-NB
C-----------------------------------------------------------------------
c	OPEN(UNIT=1,FILE='s.p')
c	PRINT*,'  '
c	L = 0
c	DO I = 1 , NC
c	 L = L + 1
c	 IF(L.EQ.1)THEN
c	  WRITE(1,13) X(MC(1,I)),Y(MC(1,I)),0.0,
c    *              X(MC(2,I)),Y(MC(2,I)),0.0,
c     *              X(MC(3,I)),Y(MC(3,I)),0.0
c	 ELSEIF(I.GT.1.AND.I.LT.NC)THEN
c	  WRITE(1,14) X(MC(1,I)),Y(MC(1,I)),0.0,
c     *              X(MC(2,I)),Y(MC(2,I)),0.0,
c     *              X(MC(3,I)),Y(MC(3,I)),0.0
c	 ELSE
c	  WRITE(1,15) X(MC(1,I)),Y(MC(1,I)),0.0,
c     *              X(MC(2,I)),Y(MC(2,I)),0.0,
c     *              X(MC(3,I)),Y(MC(3,I)),0.0
c	 ENDIF
c	ENDDO
c 13   FORMAT(1X,'{Polygon[{{',F6.2,',',F6.2,',',F6.2,'},{'
c     &  ,F6.2,',',F6.2,',',F6.2,'},{',F6.2,',',F6.2,',',F6.2,'}}],')
c 14   FORMAT(1X,'Polygon[{{',F6.2,',',F6.2,',',F6.2,'},{'
c     &  ,F6.2,',',F6.2,',',F6.2,'},{',F6.2,',',F6.2,',',F6.2,'}}],')
c 15   FORMAT(1X,'Polygon[{{',F6.2,',',F6.2,',',F6.2,'},{'
c     &  ,F6.2,',',F6.2,',',F6.2,'},{',F6.2,',',F6.2,',',F6.2,'}}]}')
c	CLOSE(1)
C-----------------------------------------------------------------------
C       INITIALIZATION OF VECTORS & MATRIX
	DO  M = 1 , NP
	 DO N = 1 , NP
	  C(M,N) = 0.0
	  T(M,N) = 0.0
	 ENDDO
	ENDDO
C-----------------------------------------------------------------------
	DO I = 1 , NC
	 DO J = 1 , 3
	  K = MC(J,I)
	  XL(J) = X(K)
	  YL(J) = Y(K)
	 ENDDO
	 P(1) = YL(2) - YL(3)
	 P(2) = YL(3) - YL(1)
	 P(3) = YL(1) - YL(2)
	 Q(1) = XL(3) - XL(2)
	 Q(2) = XL(1) - XL(3)
	 Q(3) = XL(2) - XL(1)
	 AREA = 0.5*ABS( P(2)*Q(3)-Q(2)*P(3) )
C---->   DETERMINE COEFFICIENT MATRIX FOR ELEMENT I
	 DO M = 1 , 3
	  DO N =  1 , 3
	   CE(M,N) = ( P(M)*P(N) + Q(M)*Q(N) )/(4.0*AREA)
	  ENDDO
	 ENDDO	
C---->   ASSEMBLE GLOBALLY  - FIND C(I,J) & T(I,J)
	 DO J = 1 , 3
	  IR = MC(J,I)
	  DO L = 1 , 3
	   IC = MC(L,I)
	   C(IR,IC) = C(IR,IC) + CE(J,L)
	   IF(J.NE.L)THEN
	    T(IR,IC) = T(IR,IC) + AREA/12.0
	   ELSE
	    T(IR,IC) = T(IR,IC) + AREA/6.0
	   ENDIF
	  ENDDO
	 ENDDO
	ENDDO
C-----------------------------------------------------------------------
C       DETERMINE  LF(I)= LIST OF FREE NODES
	NF = 0
	DO 100 I = 1 , NP
	 DO K = 1 , NB
	  IF(I.EQ.MB(K)) GOTO 100
	 ENDDO
	 NF = NF + 1
	 LF(NF) = I
 100  CONTINUE
	PRINT*,' NO. OF FREE NODES =', NF, '       NP-NB=', NP-NB
C---------------<<   FROM C & T FIND C_ff & T_ff   >>---------------------                   
	DO I = 1 , NF
	 DO J = 1 , NF
	  C(I,J) = C( LF(I), LF(J) )
	  T(I,J) = T( LF(I), LF(J) )
	 ENDDO
	ENDDO
	CALL INVERSE(T,NF,IMAX)
	DO I = 1 , NF
	 DO J = 1 , NF
	  DO K = 1 , NF
	   G(I,J) = G(I,J) + T(I,K)*C(K,J)
	  ENDDO
	 ENDDO
	ENDDO
C	CALL INVERSE(G,NF,MAX)
C      CALL POWER(G,LAMBDA,X,MAX,NF,I)
C	PRINT*,' NUMBER OF ITERATION=',I
	CALL DEVCRG(NF, G, MAX, EVAL, EVEC, MAX)
C      AK2 = SQRT(1./LAMBDA)
      DO I = NF, NF-7,-1
       AK2 = SQRT(EVAL(I))
	 LAMBDA = 2*PI/AK2
	 FR = 15.*AK2/PI
	 WRITE(*,'(3X,A,F10.4,A)')' TM CUTOFF FREQUENCY: FC_NUMERIC',FR
     & ,' [GHz]'
	 WRITE(2,'(3X,A,F10.4,A)')' TM CUTOFF FREQUENCY: FC_NUMERIC',FR
     & ,' [GHz]'
	ENDDO

C----------------------------------------------------------------------------------
      OPEN(3,FILE='F.P')

	DO I = 1 , NF
	 WRITE(3,*) X(I),Y(I),CDABS(EVEC(1,I))
	ENDDO
37    FORMAT(1X,F10.4,3X,F10.4,3X,F15.8)
	STOP
	END
C**********************************************************************
      SUBROUTINE SIDE(NC,MC,ML,NL,MS,NS)
      IMPLICIT INTEGER (I-N)
	DIMENSION MC(3,*),ML(2,*),MS(2,*)
	DO I= 1, NL
	 DO J = 1, 2
	  MS(J,I) = 0
	 ENDDO
	ENDDO
	DO K = 1 , NL
	 K1 = ML(1,K)
	 K2 = ML(2,K)
	 DO J = 1 , NC
        J1 = MC(1,J)
	  J2 = MC(2,J)
	  J3 = MC(3,J)
	  DO I = J+1 , NC
	   I1 = MC(1,I)
	   I2 = MC(2,I)
	   I3 = MC(3,I)
	   L1 = 0
	   IF(K1.EQ.I1.OR.K1.EQ.I2.OR.K1.EQ.I3) L1 = 1
	   L2 = 0	   	  
         IF(K2.EQ.I1.OR.K2.EQ.I2.OR.K2.EQ.I3.AND.L1.EQ.1) L2 = 1
	   L3 = 0
	   IF(K1.EQ.J1.OR.K1.EQ.J2.OR.K1.EQ.J3.AND.L2.EQ.1) L3 = 1	  
	   L4 = 0
         IF(K2.EQ.J1.OR.K2.EQ.J2.OR.K2.EQ.J3.AND.L3.EQ.1) L4 = 1
	   IF(L1.EQ.1.AND.L2.EQ.1.AND.L3.EQ.1.AND.L4.EQ.1) THEN
		MS(1,K)= I
	    MS(2,K)= J
	   ENDIF	  	   	  
	  ENDDO
	 ENDDO
	ENDDO
	NS = 0 
	DO K = 1 , NL
	 IF(MS(1,K).EQ.0.OR.MS(2,K).EQ.0)THEN
	  NS = NS + 1
	 ENDIF
	ENDDO	 
	RETURN
	END
c***********************************************************************
	 SUBROUTINE TESTP(X,Y,A,B,ID,K,NP)
	 IMPLICIT NONE
	 REAL X(*),Y(*),A,B,A1,B1,R
	 INTEGER K,NP,ID
	 DO K = 1 , NP
	   A1 = ABS(A - X(K))
	   B1 = ABS(B - Y(K))
	   R = SQRT( A1*A1 + B1*B1  )
	   IF(R.LT.1.D-4)THEN
	    ID = 0
	    GOTO 100
	   ENDIF
	 ENDDO
	 ID = 1
	 NP = NP + 1
	 X(NP) = A
	 Y(NP) = B
 100   CONTINUE
	 RETURN
	 END
C***********************************************************************
      SUBROUTINE BPOINT(NP,MS,ML,NL,MB,NB)
      IMPLICIT NONE
	INTEGER ML(2,*),MS(2,*),MB(*),NB,NP,NL,I,K,I1,I2,ID,J
	NB = 0
	DO I = 1 , NP
	 DO K = 1 , NL
	  IF(MS(1,K).EQ.0.OR.MS(2,K).EQ.0)THEN
	   I1 = ML(1,K)
	   I2 = ML(2,K)
	   IF(I1.EQ.I.OR.I2.EQ.I)THEN
	    ID = 0
	    DO J= 1 , NB
	     IF(MB(J).EQ.I)ID = 1
	    ENDDO
	    IF(ID.EQ.0)THEN
	     NB = NB + 1
	     MB(NB) =  I
	    ENDIF
	   ENDIF
	  ENDIF	  
	 ENDDO
	ENDDO
	RETURN
	END
C***********************************************************************
	SUBROUTINE TEST(X,Y,MC,NC)
	IMPLICIT NONE
	REAL X(*),Y(*),A,B,A1,B1,A2,B2,R
	INTEGER MC(3,*),I,J,NC
	DO I = 1 , NC
	 DO J = 1 , NC
	  IF(I.NE.J)THEN
	   A1 = ( X(MC(1,I)) + X(MC(2,I)) + X(MC(3,I)) )/3.
	   A2 = ( X(MC(1,J)) + X(MC(2,J)) + X(MC(3,J)) )/3.
	   A = A1 - A2
	   B1 = ( Y(MC(1,I)) + Y(MC(2,I)) + Y(MC(3,I)) )/3.
	   B2 = ( Y(MC(1,J)) + Y(MC(2,J)) + Y(MC(3,J)) )/3.
	   B = B1 - B2
	   R = SQRT(A*A+B*B)
	   IF(R.LT.1.E-3)THEN
	    PRINT*,' SOMETHING WRONG !!!!!!! ??'
	    PRINT*, I,J
	    PAUSE
	   ENDIF
	  ENDIF
	 ENDDO
	ENDDO
	PRINT*,'<<< THERE IS NO OVERLAP IN THIS PROGRAM >>>'
	RETURN
	END
C***********************************************************************
	SUBROUTINE TRI2ML(MC,NC,ML,NL)
	IMPLICIT NONE
	INTEGER NEXT,L1,L2,NC,ML(2,*),MC(3,*),NL,I,J,N
	DO I = 1 , NC
	 DO J = 1 , 3
	  L1 = MC(J,I)
	  IF(J+1.EQ.4) THEN
	   L2 = MC(1,I)
	  ELSE
	   L2 = MC(J+1,I)
	  ENDIF
	  NEXT = 0
	  DO N = 1 , NL
	   IF((ML(1,N).EQ.L1.AND.ML(2,N).EQ.L2).OR.(ML(1,N).EQ.L2
     &      .AND.ML(2,N).EQ.L1)) THEN
	    NEXT=1
	    GO TO 10
	   ENDIF
	  ENDDO
10      IF(NEXT.NE.1) THEN
	   NL = NL + 1
	   ML(1,NL) = L1
	   ML(2,NL) = L2
	  ENDIF
	 ENDDO
	ENDDO
	RETURN
	END
C***********************************************************************
	SUBROUTINE INVERSE(A,N,MAX)
C------>INVERT SYMETRIC MATRIX A(MAX,MAX)
	IMPLICIT NONE
	INTEGER I,MAX,J,N,K
	REAL A(MAX,MAX),D
	DO K = 1 , N
	 D = A(K,K)
	 DO J = 1 , N
	  A(K,J) = - A(K,J)/D
	 ENDDO
	 DO I = 1 , N
	  IF(I.NE.K)THEN
	   DO J = 1 , N
	    IF(J.NE.K) A(I,J) = A(I,J) + A(I,K)*A(K,J)
	   ENDDO
	   A(I,K) = A(I,K)/D
	  ENDIF
	 ENDDO
	 A(K,K) = 1.0/D
	ENDDO
	RETURN
	END
C***********************************************************************
      SUBROUTINE POWER(A,LAMBDA,X,MAX,N,K)
      IMPLICIT NONE
      INTEGER N,K,I,J,MAXIT,MAX
      REAL A(MAX,MAX),X(MAX),Y(500),LAMBDA,R,S,D,TOL
      MAXIT = 100
      TOL = 1.E-15
      R = 1.
      DO I= 1 , N
	 Y(I) = 1.
      ENDDO
      DO K = 1 , MAXIT
	 S = 0.0
	 DO I =1 , N
	  S = S + Y(I)*Y(I)
	 ENDDO
	 DO I = 1 , N
	  Y(I) = Y(I)/SQRT(S)
	 ENDDO
	 DO I = 1 , N
	  S = 0.0
	  DO J = 1 , N
	   S = S + A(I,J)*Y(J)
	  ENDDO
	  X(I) = S/R
	 ENDDO
	 S = 0.0
	 DO I =1 , N
	  S = S + X(I)*X(I)
	 ENDDO
	 D = 0.0
	 DO I = 1, N
	  D = D + X(I)*Y(I)/R
	 ENDDO
	 LAMBDA = S/D
	 IF(ABS(R-LAMBDA).LT.TOL)THEN
	  RETURN
	 ELSE
	  R = LAMBDA
	  DO J = 1 , N
	   Y(J) = X(J)
	  ENDDO
	  IF(K.EQ.MAXIT)PRINT*,'NO CONVERGENCE TO MAX. ITERATION'
	 ENDIF
      ENDDO
      END
C***********************************************************************
	SUBROUTINE ELIPTIC(A,B,N,DPH1,X,Y,NC,NP,MC)
	IMPLICIT NONE
	REAL X(*),Y(*),PHI,DPH,DA,DB,PI,A,B,A1,B1,DPH1
	INTEGER N,M(20,20),K,I,J,K1,NS,NC,ID,NP,MC(3,*)
	PI = DACOS(-1.D0)
	DPH = PI*DPH1/180.
	NS = 2*PI/DPH
	DA = A/N
	DB = B/N
	DO K = 1 , NS
	 PHI = (K-1)*DPH
	 DO I = 1 , N
	  DO J = 1 , N
	   IF (J .LE. I) THEN
	    IF(I.EQ.1)THEN
	     A1 = 0.0
	     B1 = 0.0
	    ELSE
	     A1 = DA*I*COS((J-1)*(DPH)/(I-1)+PHI)
	     B1 = DB*I*SIN((J-1)*(DPH)/(I-1)+PHI)
	    ENDIF
	    CALL TESTP(X,Y,A1,B1,ID,K1,NP)
	    IF(ID.EQ.0)THEN
	     M(I,J) = K1
	    ELSE
	     M(I,J) = NP
	    ENDIF
	   ENDIF
	  ENDDO
	 ENDDO
	 DO I = 1 , N-1
	  DO J = 1 , N-1
	   IF (J .LE. I) THEN
	    NC = NC + 1
	    MC(1,NC) = M(I,J)
	    MC(2,NC) = M(I+1,J)
	    MC(3,NC) = M(I+1,J+1)
	    IF (J .LT. I) THEN
	     NC = NC + 1
	     MC(1,NC) = M(I,J)
	     MC(2,NC) = M(I+1,J+1)
	     MC(3,NC) = M(I,J+1)
	    ENDIF
	   ENDIF
	  ENDDO
	 ENDDO
	ENDDO
	RETURN
	END
c***********************************************************************
