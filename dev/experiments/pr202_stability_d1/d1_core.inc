/*
** d1_core.inc -- PR-202 D1 main study body (top-level code). Included by
** d1_run_m0.e / d1_run_m1.e, which set d1Model (0 AIDS, 1 QUAIDS) and
** d1Seeds. Protocol: README.md. Dev seeds 1-30 only.
**
** Output (appended; delete the three out files of the model before a rerun):
**   out/seeds_m<q>.csv  one row per seed   (columns: out/columns.txt)
**   out/arms_m<q>.csv   one row per restart arm
**   out/probe_m<q>.csv  one row per probe start (caller-converged seeds)
*/

d1Tobs = 3000;
d1NArms = 17;

struct quaidsControl aCtl;
struct quaidsControl ctlStone;
struct quaidsControl ctlArm;
struct quaidsOut qOut;
struct quaidsOut stone;
struct quaidsOut aOut;
struct _quaidsDirectOut dOut;

d1Tag = ftos(d1Model, "%*.*lf", 1, 0);
fSeeds = "out/seeds_m" $+ d1Tag $+ ".csv";
fArms = "out/arms_m" $+ d1Tag $+ ".csv";
fProbe = "out/probe_m" $+ d1Tag $+ ".csv";
if filesa(fSeeds) $/= "" or filesa(fArms) $/= "" or filesa(fProbe) $/= "";
    print "D1: output files for model" d1Model "already exist -- delete them to rerun. STOP.";
    end;
endif;

si = 1;
do while si <= rows(d1Seeds);
    seed = d1Seeds[si];
    if seed < 1 or seed > 30;
        print "D1: seed" seed "is not a development seed -- STOP.";
        end;
    endif;

    aCtl = quaidsControlCreate;
    aCtl.linear = 1-d1Model;
    aCtl.maxiter = 100;
    aCtl.err = .0001;
    aCtl.homogenous = 1;

    { w, intcpt, prices, totexp, instr, trueParams } = _quaidsSyntheticDGP(d1Tobs, seed, d1Model, 1);

    /* ---- caller fit (arm 1) and Stone reference ---- */
    t0 = hsec;
    qOut = quaidsFit(w, intcpt, prices, totexp, instr, aCtl);
    tUser = (hsec-t0)/100;
    ctlStone = aCtl;
    ctlStone.maxiter = 1;
    t0 = hsec;
    stone = quaidsFit(w, intcpt, prices, totexp, instr, ctlStone);
    tStone = (hsec-t0)/100;

    bStone = stone.homogB;
    intFull = stone.intcptFull;
    u = stone.u;
    ng = stone.ng;
    nGoods = cols(prices);
    n1 = nGoods-1;
    nIntFull = cols(intFull);
    scaleVec = _directObjScale(bStone, n1);
    sameFirstStage = _d1Same(qOut.u, u) and _d1Same(qOut.intcptFull, intFull);

    { bsErr, pfErr } = _d1Labels(qOut, trueParams, nIntFull, n1);
    t0 = hsec;
    { critUser, shrUser } = _d1Crit(qOut.homogB, w, intFull, prices, totexp, u, aCtl, ng, n1, scaleVec);
    tCrit = (hsec-t0)/100;
    { critStone, shrStone } = _d1Crit(bStone, w, intFull, prices, totexp, u, aCtl, ng, n1, scaleVec);
    { critTrue, shrTrue } = _d1Crit(_directTrueRaw(trueParams, nIntFull, n1, nGoods), w, intFull, prices, totexp, u, aCtl, ng, n1, scaleVec);
    { tailUp, tailRho, allUp } = _d1History(qOut.iterHistory);
    finiteB = _d1Finite(qOut.homogB) and _d1Finite(qOut.bestB);

    /* ---- restart arms ---- */
    starts = _d1AllStarts(bStone, nIntFull, n1, d1Model);
    if d1Model == 0;
        /* integrity: AIDS recipe is draw-for-draw the prototype's */
        startsProto = _quaidsDirectAllStarts(bStone, nIntFull, n1);
        if not _d1Same(starts, startsProto);
            print "D1: AIDS starts differ from _quaidsDirectAllStarts -- STOP.";
            end;
        endif;
    endif;
    tArms = zeros(d1NArms, 1);
    arm = 1;
    do while arm <= d1NArms;
        t0 = hsec;
        if arm == 1;
            aOut = qOut;
        else;
            ctlArm = aCtl;
            if arm == 2;
                ctlArm.relax = .75;
            else;
                ctlArm.b0 = starts[(arm-2)*ng+1:(arm-1)*ng, .];
            endif;
            aOut = quaidsFit(w, intcpt, prices, totexp, instr, ctlArm);
        endif;
        if arm == 1;
            tArms[arm] = tUser;
        else;
            tArms[arm] = (hsec-t0)/100;
        endif;
        { aCrit, aShr } = _d1Crit(aOut.homogB, w, intFull, prices, totexp, u, aCtl, ng, n1, scaleVec);
        { armBsErr, armPfErr } = _d1Labels(aOut, trueParams, nIntFull, n1);
        aFinite = _d1Finite(aOut.homogB) and _d1Finite(aOut.bestB);
        aValid = (aOut.converged == 1) and aFinite and (aOut.symValid == 1) and _d1Finite(aCrit);
        if aFinite and finiteB;
            aCoefDist = maxc(maxc(abs(aOut.homogB[1:ng-1, 1:n1] - qOut.homogB[1:ng-1, 1:n1])));
        else;
            aCoefDist = miss(0, 0);
        endif;
        if _d1Finite(aShr) and _d1Finite(shrUser);
            aShareDist = maxc(abs(aShr' - shrUser'));
        else;
            aShareDist = miss(0, 0);
        endif;
        if aFinite;
            aVec = vec(aOut.homogB[1:ng-1, 1:n1]);
        else;
            aVec = miss(zeros((ng-1)*n1, 1), 0);
        endif;
        call _pilotAppendRow(fArms, d1Model|seed|arm|aOut.converged|aOut.iterations|aOut.symValid
            |aFinite|aValid|aCrit|(aCrit-critUser)|aCoefDist|aShareDist|armBsErr|armPfErr|tArms[arm]
            |aShr'|aVec);
        arm = arm+1;
    endo;

    /* ---- criterion probe (caller-converged only) ---- */
    probeRun = 0;
    probeCritL = miss(0, 0);
    probeCritC = miss(0, 0);
    probePfL = miss(0, 0);
    probePfC = miss(0, 0);
    probeDistL = miss(0, 0);
    probeDistC = miss(0, 0);
    tProbeL = 0;
    tProbeC = 0;
    if qOut.converged == 1;
        probeRun = 1;
        if d1Model == 0;
            t0 = hsec;
            dOut = _quaidsDirectFit(w, intcpt, prices, totexp, instr, aCtl);
            tProbeL = (hsec-t0)/100;
            if not (_d1Same(dOut.bStone, bStone) and _d1Same(dOut.u, u));
                print "D1: probe first stage differs from the Stone fit -- STOP.";
                end;
            endif;
            s = 1;
            do while s <= 16;
                raw = dOut.startRaw[(s-1)*ng+1:s*ng, .];
                pPf = _d1PfErr(raw, trueParams, nIntFull, n1);
                if _d1Finite(raw) and finiteB;
                    pDist = maxc(maxc(abs(raw[1:ng-1, .] - qOut.homogB[1:ng-1, 1:n1])));
                else;
                    pDist = miss(0, 0);
                endif;
                call _pilotAppendRow(fProbe, d1Model|seed|2|s|dOut.startTable[s, 2]|dOut.startTable[s, 3]
                    |dOut.startTable[s, 4]|(dOut.startTable[s, 4]-critUser)|pPf|pDist|miss(0, 0));
                s = s+1;
            endo;
            if dOut.ok;
                probeCritL = dOut.homogCrit;
                probePfL = _d1PfErr(dOut.bRaw, trueParams, nIntFull, n1);
                probeDistL = maxc(maxc(abs(dOut.bRaw[1:ng-1, .] - qOut.homogB[1:ng-1, 1:n1])));
            endif;
        else;
            bestL = 0;
            bestC = 0;
            s = 1;
            do while s <= 16;
                bStart = starts[(s-1)*ng+1:s*ng, .];
                theta0 = _directObjPack(bStart, n1)./scaleVec;
                /* cold LM (E2 method 2) */
                t0 = hsec;
                { thEnd, fEnd, rc, gn, it, rej, diagv } = _directLMHomotopyDiag(theta0, w, intFull,
                    prices, totexp, u, aCtl, ng, n1, scaleVec, 500, 1e-3, 1e-6, 0, 1, 0, 0, 0);
                tS = (hsec-t0)/100;
                tProbeL = tProbeL + tS;
                bEnd = _directObjUnpack(thEnd.*scaleVec, ng, n1);
                { cE, shE } = _d1Crit(bEnd, w, intFull, prices, totexp, u, aCtl, ng, n1, scaleVec);
                el = (rc == 0) and _d1Finite(cE) and _d1Finite(bEnd);
                pPf = _d1PfErr(bEnd[., 1:n1], trueParams, nIntFull, n1);
                if _d1Finite(bEnd) and finiteB;
                    pDist = maxc(maxc(abs(bEnd[1:ng-1, 1:n1] - qOut.homogB[1:ng-1, 1:n1])));
                else;
                    pDist = miss(0, 0);
                endif;
                call _pilotAppendRow(fProbe, d1Model|seed|2|s|rc|el|cE|(cE-critUser)|pPf|pDist|tS);
                if el;
                    if bestL == 0;
                        bestL = s; probeCritL = cE; probePfL = pPf; probeDistL = pDist;
                    elseif cE > probeCritL;
                        bestL = s; probeCritL = cE; probePfL = pPf; probeDistL = pDist;
                    endif;
                endif;

                /* continuation + LM, stage zero on (E2 method 3) */
                { thEnd, fEnd, finHom, tS, info } = _pilotContinuation(theta0, w, intFull, prices,
                    totexp, u, aCtl, ng, n1, scaleVec, 500, 1e-3, 1e-6, .25, .01, 1, 0);
                tProbeC = tProbeC + tS;
                cOk = (info[1] == 1) and (finHom == 1) and (info[2] == 1) and (info[14] == 1) and (info[15] == 1);
                bEnd = _directObjUnpack(thEnd.*scaleVec, ng, n1);
                { cE, shE } = _d1Crit(bEnd, w, intFull, prices, totexp, u, aCtl, ng, n1, scaleVec);
                el = cOk and _d1Finite(cE) and _d1Finite(bEnd);
                pPf = _d1PfErr(bEnd[., 1:n1], trueParams, nIntFull, n1);
                if _d1Finite(bEnd) and finiteB;
                    pDist = maxc(maxc(abs(bEnd[1:ng-1, 1:n1] - qOut.homogB[1:ng-1, 1:n1])));
                else;
                    pDist = miss(0, 0);
                endif;
                call _pilotAppendRow(fProbe, d1Model|seed|3|s|(1-cOk)|el|cE|(cE-critUser)|pPf|pDist|tS);
                if el;
                    if bestC == 0;
                        bestC = s; probeCritC = cE; probePfC = pPf; probeDistC = pDist;
                    elseif cE > probeCritC;
                        bestC = s; probeCritC = cE; probePfC = pPf; probeDistC = pDist;
                    endif;
                endif;
                s = s+1;
            endo;
        endif;
    endif;

    call _pilotAppendRow(fSeeds, d1Model|seed|qOut.converged|qOut.iterations|aCtl.maxiter
        |qOut.finalErr|qOut.symValid|finiteB|bsErr|pfErr|critUser|qOut.homogCrit
        |critStone|critTrue|tailUp|tailRho|allUp|sameFirstStage
        |probeRun|probeCritL|probeCritC|probePfL|probePfC|probeDistL|probeDistC
        |tUser|tStone|tCrit|sumc(tArms)|tProbeL|tProbeC);

    print "D1 m" d1Model "seed" seed "conv" qOut.converged "it" qOut.iterations "bsErr" bsErr
        "pfErr" pfErr "critUser" critUser "critStone" critStone "probeL" probeCritL "probeC" probeCritC
        "tArms" sumc(tArms) "tProbe" tProbeL+tProbeC;
    si = si+1;
endo;
print "D1 RUN COMPLETE model" d1Model;
