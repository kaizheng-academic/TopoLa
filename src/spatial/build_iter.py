"""Instrument both transfer stages in the R 4.5.3 Hartigan-Wong routine.
Original source in vendor/kmns.f, from https://raw.githubusercontent.com/wch/r-source/tags/R-4-5-3/src/library/stats/src/kmns.f .
The local changes use R's licensing terms. No system R files are edited.
"""
from pathlib import Path
import subprocess,shutil,os
here=Path(__file__).resolve().parent
lines=(here/'vendor/kmns.f').read_text().splitlines()
a=['C TopoLa experimental adaptation. 2026-12-16. See build_iter.py',
   'C Z is a symmetric interaction matrix with zero diagonal.',
   'C U is the up-to-date cluster support. B multiplies the support.']
for i,t in enumerate(lines,1):
    if i in (133,353,369,370,371,445):continue
    if i in (12,131,145,205,333):t=t.rstrip()[:-1]+', Z, U, B, MOVES, GAIN)'
    if i==12:t=t[:-1]+', DELAY, FIRST)'
    if i in (12,131,145,205,333):t=t[:-1]+', F, QSUM)'
    if i==12:t=t[:-1]+', SEEDLAB)'
    if i==19:a+=['      INTEGER SEEDLAB(M)']
    if i==75:
        a+=['        IF(SEEDLAB(1).GT.0) THEN',
            '          IF(IC1(I).NE.SEEDLAB(I)) IC2(I)=IC1(I)',
            '          IC1(I)=SEEDLAB(I)',
            '        END IF']
    if i==19:a+=['      INTEGER DELAY, FIRST(M)','      DOUBLE PRECISION B0']
    if i==124:a+=['      B0=B','      FIRST=IC1','      IF (DELAY .GT. 0) B=0.0d0']
    if i==125:a+=['        IF (IJ .EQ. DELAY+1 .AND. DELAY .GT. 0) THEN',
        '           B=B0','           FIRST=IC1','           INDX=0','           MOVES=0','           GAIN=0.0d0',
        '           ITRAN(1:K)=1','           NCP(1:K)=-1',
        '           U=0.0d0','           IF (B .GT. 0.0d0) THEN',
        '              DO I=1,M','                 U(:,IC1(I))=U(:,IC1(I))+Z(:,I)',
        '              END DO','           END IF','        END IF']
    if i==135+1:t=t.replace('IF (INDX .EQ. M)', 'IF (INDX .EQ. M .AND. IJ .GT. DELAY)')
    if i in (19,216,346):
        a+=['      DOUBLE PRECISION Z(M,M), U(M,K), B, GAIN','      INTEGER MOVES, JJ','      DOUBLE PRECISION F(0:M+1), QSUM(K)']
    if i==123:
        a+=['      MOVES=0','      GAIN=0.0d0','      U=0.0d0',
            '      IF (B .GT. 0.0d0) THEN',
            '         DO I=1,M',
            '            U(:,IC1(I))=U(:,IC1(I))+Z(:,I)',
            '         END DO','      END IF']
    if i==130:
        a+=['        QSUM=0.0d0',
            '        IF(B.GT.0.0d0) THEN',
            '          DO I=1,M',
            '            QSUM(IC1(I))=QSUM(IC1(I))+U(I,IC1(I))',
            '          END DO',
            '        END IF']
    if i in (255,396):t+=' - B*U(I,L1)'
    if i==265:t+=' - B*U(I,L2)'
    if i==275:t='           RR = (R2 + B*U(I,L)) / AN2(L)'
    if i==282:t+=' - B*U(I,L)'
    if i==403:t='           R2 = (D(I) + B*U(I,L2)) / AN2(L2)'
    if i in (255,396,265,275,282,403):
        lab='L1' if i in (255,396) else ('L' if i in (275,282) else 'L2')
        delta=-1 if lab=='L1' else 1
        j='NC('+lab+')'
        q='F('+j+('%+d'%delta)+')'
        t=t.replace('B*U(I,'+lab+')','B*('+q+'*U(I,'+lab+')+'+str(.5*delta)+'d0*('+q+'-F('+j+'))*QSUM('+lab+'))')
        t=t.replace('+-0.5d0','-0.5d0')
    if i in (312,436):
        a+=['          MOVES=MOVES+1',
            '          GAIN=GAIN+D(I)-R2' if i==312 else '          GAIN=GAIN+(R2-DD)*AL2/ALT',
            '          IF (B .GT. 0.0d0) THEN',
            '            QSUM(L1)=QSUM(L1)-2.0d0*U(I,L1)',
            '            QSUM(L2)=QSUM(L2)+2.0d0*U(I,L2)',
            '            DO JJ=1,M',
            '              U(JJ,L1)=U(JJ,L1)-Z(JJ,I)',
            '              U(JJ,L2)=U(JJ,L2)+Z(JJ,I)',
            '            END DO','          END IF']
    a.append(t)
p=here/'hw_iter.f';p.write_text('\n'.join(a)+'\n')
cc=os.environ.get('FC') or shutil.which('gfortran') or 'gfortran'
import sys,tempfile
with tempfile.TemporaryDirectory() as wd:
    temp=Path(wd)/'compute.s'
    subprocess.run([cc,'-O3','-S','-ffixed-line-length-none','-ffp-contract=off','-fPIC',str(p),'-o',str(temp)],check=True)
    subprocess.run((['/usr/bin/clang','-dynamiclib'] if sys.platform=='darwin' else [cc,'-shared'])+[str(temp),'-o',str(here/'hw_iter.so')],check=True)
