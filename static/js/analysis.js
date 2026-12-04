(function (root) {
  "use strict";

  const supportDofs = { simple: [1], pin: [0, 1], fixed: [0, 1, 2] };
  const supportReactions = { simple: ["Ry"], pin: ["Rx", "Ry"], fixed: ["Rx", "Ry", "M"] };

  function number(data, key) {
    const raw = data && data[key];
    const value = raw === null || raw === undefined || (typeof raw === "string" && raw.trim() === "")
      ? NaN
      : Number(raw);
    if (!Number.isFinite(value)) throw new Error(`La valeur « ${key} » doit être un nombre fini.`);
    return value;
  }

  function positive(data, key, zero = false) {
    const value = number(data, key);
    if (value < 0 || (!zero && value === 0)) {
      throw new Error(`La valeur « ${key} » doit être ${zero ? "positive ou nulle" : "strictement positive"}.`);
    }
    return value;
  }

  function result(type, title, model, results, checks = [], diagrams = []) {
    return { type, title, model, results, checks, diagrams };
  }

  function solve(matrix, rhs) {
    const n = rhs.length;
    if (!n) return [];
    const a = matrix.map((row, i) => row.slice().concat(rhs[i]));
    for (let col = 0; col < n; col += 1) {
      let pivot = col;
      for (let row = col + 1; row < n; row += 1) {
        if (Math.abs(a[row][col]) > Math.abs(a[pivot][col])) pivot = row;
      }
      if (Math.abs(a[pivot][col]) < 1e-12) throw new Error("La structure est instable : la rigidité est singulière.");
      [a[col], a[pivot]] = [a[pivot], a[col]];
      const divisor = a[col][col];
      for (let j = col; j <= n; j += 1) a[col][j] /= divisor;
      for (let row = 0; row < n; row += 1) {
        if (row === col) continue;
        const factor = a[row][col];
        for (let j = col; j <= n; j += 1) a[row][j] -= factor * a[col][j];
      }
    }
    return a.map((row) => row[n]);
  }

  function rank(matrix) {
    const a = matrix.map((row) => row.slice());
    if (!a.length) return 0;
    let r = 0;
    for (let col = 0; col < a[0].length && r < a.length; col += 1) {
      let pivot = r;
      for (let row = r + 1; row < a.length; row += 1) {
        if (Math.abs(a[row][col]) > Math.abs(a[pivot][col])) pivot = row;
      }
      if (Math.abs(a[pivot][col]) < 1e-10) continue;
      [a[r], a[pivot]] = [a[pivot], a[r]];
      const divisor = a[r][col];
      a[r] = a[r].map((x) => x / divisor);
      for (let row = 0; row < a.length; row += 1) {
        if (row === r) continue;
        const factor = a[row][col];
        a[row] = a[row].map((x, i) => x - factor * a[r][i]);
      }
      r += 1;
    }
    return r;
  }

  function poly(coefficients) {
    const terms = [];
    coefficients.forEach((value, power) => {
      if (Math.abs(value) < 1e-10) return;
      const sign = value < 0 ? "-" : "+";
      const magnitude = Number(Math.abs(value).toPrecision(6)).toString();
      terms.push([sign, power === 0 ? magnitude : power === 1 ? `${magnitude}*x` : `${magnitude}*x^${power}`]);
    });
    if (!terms.length) return "0";
    return `${terms[0][0] === "-" ? "-" : ""}${terms[0][1]}${terms.slice(1).map(([s, t]) => ` ${s} ${t}`).join("")}`;
  }

  function prepareSupports(data, length) {
    if (!data.supports || typeof data.supports !== "object" || Array.isArray(data.supports)) {
      throw new Error("Il faut choisir les appuis de la poutre.");
    }
    const supports = [];
    for (const [side, x] of [["left", 0], ["right", length]]) {
      const type = data.supports[side];
      if (!Object.prototype.hasOwnProperty.call({ none: 1, ...supportDofs }, type)) throw new Error("Type d'appui inconnu.");
      if (type !== "none") supports.push({ id: side, x, type, label: side === "left" ? "Gauche" : "Droite" });
    }
    const intermediates = data.intermediate_supports === undefined ? [] : data.intermediate_supports;
    if (!Array.isArray(intermediates) || intermediates.length > 30) throw new Error("Il faut fournir une liste de 0 à 30 appuis intermédiaires.");
    intermediates.forEach((support, index) => {
      if (!support || typeof support !== "object") throw new Error("Chaque appui intermédiaire doit être un objet valide.");
      const x = number(support, "x");
      if (!(x > 0 && x < length)) throw new Error("Un appui intermédiaire doit être situé entre 0 et L.");
      if (!["simple", "pin", "fixed"].includes(support.type)) throw new Error("Type d'appui intermédiaire inconnu.");
      supports.push({ id: support.id || `intermediate-${index + 1}`, x, type: support.type, label: `Appui ${index + 1}` });
    });
    supports.sort((a, b) => a.x - b.x);
    for (let i = 1; i < supports.length; i += 1) {
      if (Math.abs(supports[i].x - supports[i - 1].x) <= 1e-10) throw new Error("Deux appuis ne peuvent pas occuper la même position.");
    }
    return supports;
  }

  function prepareLoads(loads, length) {
    if (!Array.isArray(loads) || loads.length > 50) throw new Error("Il faut fournir une liste de 0 à 50 charges.");
    const forces = [], moments = [], distributed = [];
    loads.forEach((load) => {
      if (!load || typeof load !== "object") throw new Error("Chaque charge doit être un objet valide.");
      if (load.type === "force" || load.type === "moment") {
        const x = number(load, "x");
        if (x < 0 || x > length) throw new Error(`La position d'une ${load.type === "force" ? "force" : "moment"} doit être entre 0 et L.`);
        if (load.type === "force") forces.push({ x, fx: number(load, "fx"), fy: number(load, "fy") });
        else moments.push({ x, m: number(load, "moment") });
      } else if (load.type === "distributed") {
        const start = number(load, "start"), end = number(load, "end");
        if (!(start >= 0 && start < end && end <= length)) throw new Error("Une charge répartie doit avoir 0 ≤ début < fin ≤ L.");
        distributed.push({ start, end, q_start: number(load, "q_start"), q_end: number(load, "q_end") });
      } else throw new Error("Type de charge inconnu.");
    });
    return { forces, moments, distributed };
  }

  function solveBeam(length, supports, forces, moments, distributed) {
    const positions = [...new Set([0, length, ...supports.map((s) => s.x), ...forces.map((f) => f.x), ...moments.map((m) => m.x), ...distributed.flatMap((q) => [q.start, q.end])])].sort((a, b) => a - b);
    const nodeAt = new Map(positions.map((x, i) => [x, i]));
    const size = positions.length * 3;
    const k = Array.from({ length: size }, () => Array(size).fill(0));
    const f = Array(size).fill(0);
    const add = (i, j, value) => { k[i][j] += value; };
    for (let node = 0; node < positions.length - 1; node += 1) {
      const x0 = positions[node], x1 = positions[node + 1], l = x1 - x0;
      const a = 3 * node, b = 3 * (node + 1);
      for (const [i, j, value] of [[a, a, 1 / l], [a, b, -1 / l], [b, a, -1 / l], [b, b, 1 / l]]) add(i, j, value);
      const ids = [a + 1, a + 2, b + 1, b + 2];
      const stiffness = [[12, 6*l, -12, 6*l], [6*l, 4*l*l, -6*l, 2*l*l], [-12, -6*l, 12, -6*l], [6*l, 2*l*l, -6*l, 4*l*l]];
      ids.forEach((i, r) => ids.forEach((j, c) => add(i, j, stiffness[r][c] / l ** 3)));
      const q = distributed.find((item) => item.start <= x0 && x1 <= item.end);
      if (q) {
        const slope = (q.q_end - q.q_start) / (q.end - q.start);
        const q0 = q.q_start + slope * (x0 - q.start), q1 = q.q_start + slope * (x1 - q.start);
        f[a + 1] += l * (7*q0 + 3*q1) / 20;
        f[a + 2] += l*l * (q0/20 + q1/30);
        f[b + 1] += l * (3*q0 + 7*q1) / 20;
        f[b + 2] -= l*l * (q0/30 + q1/20);
      }
    }
    forces.forEach((load) => { const i = 3 * nodeAt.get(load.x); f[i] += load.fx; f[i + 1] += load.fy; });
    moments.forEach((load) => { f[3 * nodeAt.get(load.x) + 2] += load.m; });
    const fixed = new Set();
    supports.forEach((s) => supportDofs[s.type].forEach((dof) => fixed.add(3 * nodeAt.get(s.x) + dof)));
    const free = Array.from({ length: size }, (_, i) => i).filter((i) => !fixed.has(i));
    const displacement = Array(size).fill(0);
    if (free.length) {
      const reduced = free.map((i) => free.map((j) => k[i][j]));
      solveScaled(reduced, free.map((i) => f[i])).forEach((value, i) => { displacement[free[i]] = value; });
    }
    const residual = k.map((row, i) => row.reduce((sum, value, j) => sum + value * displacement[j], 0) - f[i]);
    const reactions = supports.map((s) => {
      const base = 3 * nodeAt.get(s.x), dofs = supportDofs[s.type];
      return { ...s, rx: dofs.includes(0) ? residual[base] : 0, ry: dofs.includes(1) ? residual[base + 1] : 0, moment: dofs.includes(2) ? residual[base + 2] : 0 };
    });
    return reactions;
  }

  function cut(x, side, forces, moments, distributed, reactions) {
    const included = (position) => position < x || (side === "right" && Math.abs(position - x) <= 1e-10);
    const actions = [...reactions.map((r) => [r.x, r.rx, r.ry]), ...forces.map((f) => [f.x, f.fx, f.fy])].filter((a) => included(a[0]));
    let n = actions.reduce((sum, a) => sum + a[1], 0);
    let t = actions.reduce((sum, a) => sum + a[2], 0);
    let m = actions.reduce((sum, a) => sum + a[2] * (x - a[0]), 0);
    m -= [...reactions.filter((r) => r.moment).map((r) => [r.x, r.moment]), ...moments.map((r) => [r.x, r.m])].filter((c) => included(c[0])).reduce((sum, c) => sum + c[1], 0);
    distributed.forEach((q) => {
      const d = Math.min(Math.max(x - q.start, 0), q.end - q.start);
      if (!d) return;
      const slope = (q.q_end - q.q_start) / (q.end - q.start);
      const area = q.q_start*d + slope*d*d/2;
      const firstMoment = q.q_start*d*d/2 + slope*d**3/3;
      t += area;
      m += d*area - firstMoment;
    });
    return [n, t, m];
  }

  function interval(start, end, forces, moments, distributed, reactions) {
    const mid = (start + end) / 2;
    const actions = [...reactions.map((r) => [r.x, r.rx, r.ry]), ...forces.map((f) => [f.x, f.fx, f.fy])].filter((a) => a[0] < mid);
    const couples = [...reactions.filter((r) => r.moment).map((r) => [r.x, r.moment]), ...moments.map((m) => [m.x, m.m])].filter((c) => c[0] < mid);
    const n = [actions.reduce((s, a) => s + a[1], 0)];
    const t = [actions.reduce((s, a) => s + a[2], 0), 0, 0];
    const m = [-couples.reduce((s, c) => s + c[1], 0), 0, 0, 0];
    actions.forEach(([x, , fy]) => { m[0] -= x * fy; m[1] += fy; });
    distributed.forEach((q) => {
      if (!(q.start < mid && mid < q.end)) return;
      const a = q.start, slope = (q.q_end - q.q_start) / (q.end - a), q0 = q.q_start;
      t[0] += -q0*a + slope*a*a/2; t[1] += q0 - slope*a; t[2] += slope/2;
      m[0] += q0*a*a/2 - slope*a**3/6; m[1] += -q0*a + slope*a*a/2;
      m[2] += q0/2 - slope*a/2; m[3] += slope/6;
    });
    return { from: start, to: end, N: poly(n), T: poly(t), M: poly(m), _coefficients: { N: n, T: t, M: m } };
  }

  function roots(c) {
    while (c.length > 1 && Math.abs(c[c.length - 1]) < 1e-12) c.pop();
    if (c.length === 1) return [];
    if (c.length === 2) return [-c[0] / c[1]];
    if (c.length === 3) {
      const [c0, c1, c2] = c, d = c1*c1 - 4*c2*c0;
      return d < 0 ? [] : [(-c1 - Math.sqrt(d))/(2*c2), (-c1 + Math.sqrt(d))/(2*c2)];
    }
    return [];
  }

  function analyzeBeam(data) {
    const length = number(data, "length");
    if (length <= 0) throw new Error("La longueur de la poutre doit être positive.");
    const supports = prepareSupports(data, length);
    const { forces, moments, distributed } = prepareLoads(data.loads, length);
    const constraints = [];
    supports.forEach((s) => {
      (s.type === "simple" ? ["Ry"] : s.type === "pin" ? ["Rx", "Ry"] : ["Rx", "Ry", "Rtheta"]).forEach((d) => {
        constraints.push(d === "Rx" ? [1, 0, 0] : d === "Ry" ? [0, 1, s.x] : [0, 0, 1]);
      });
    });
    const r = rank(constraints), type = r < 3 ? "hypostatique" : constraints.length === 3 ? "isostatique" : "hyperstatique";
    if (type === "hypostatique") return { length, beam_type: type, analysis_available: false, warning: "La poutre est hypostatique et instable : les appuis ne bloquent pas les trois mouvements de corps rigide. Les réactions et diagrammes ne sont pas uniques.", supports };
    const reactions = solveBeam(length, supports, forces, moments, distributed);
    const sum = (items, key) => items.reduce((total, item) => total + item[key], 0);
    const resultant = (q) => { const l = q.end-q.start, area = l*(q.q_start+q.q_end)/2; return [area, q.start*area + l*l*(q.q_start+2*q.q_end)/6]; };
    const residualFx = sum(reactions,"rx") + sum(forces,"fx");
    const residualFy = sum(reactions,"ry") + sum(forces,"fy") + distributed.reduce((s,q) => s+resultant(q)[0],0);
    const residualM = reactions.reduce((s,r0) => s+r0.x*r0.ry+r0.moment,0) + forces.reduce((s,f) => s+f.x*f.fy,0) + sum(moments,"m") + distributed.reduce((s,q) => s+resultant(q)[1],0);
    const checks = [
      ["Équilibre horizontal (ΣFx = 0)", residualFx, reactions.reduce((s,r0)=>s+Math.abs(r0.rx),0)+forces.reduce((s,f)=>s+Math.abs(f.fx),0), "N"],
      ["Équilibre vertical (ΣFy = 0)", residualFy, reactions.reduce((s,r0)=>s+Math.abs(r0.ry),0)+forces.reduce((s,f)=>s+Math.abs(f.fy),0)+distributed.reduce((s,q)=>s+Math.abs(resultant(q)[0]),0), "N"],
      ["Équilibre des moments (ΣM = 0)", residualM, reactions.reduce((s,r0)=>s+Math.abs(r0.x*r0.ry)+Math.abs(r0.moment),0)+forces.reduce((s,f)=>s+Math.abs(f.x*f.fy),0)+moments.reduce((s,m0)=>s+Math.abs(m0.m),0)+distributed.reduce((s,q)=>s+Math.abs(resultant(q)[1]),0), "N.m"],
    ].map(([label, value, scale, unit]) => ({ label, passed: Math.abs(value) <= 1e-7*Math.max(1,scale), detail: `Résidu : ${value.toPrecision(6)} ${unit}` }));
    const breaks = [...new Set([0,length,...supports.map(s=>s.x),...forces.map(f=>f.x),...moments.map(m0=>m0.x),...distributed.flatMap(q=>[q.start,q.end])])].sort((a,b)=>a-b);
    const intervals = [];
    for (let i=0;i<breaks.length-1;i+=1) if (breaks[i+1]>breaks[i]) intervals.push(interval(breaks[i],breaks[i+1],forces,moments,distributed,reactions));
    const diagrams = { N: [], T: [], M: [] };
    intervals.forEach((part) => {
      for(let i=0;i<=30;i+=1) {
        const x=part.from+(part.to-part.from)*i/30, side=i===0?"right":i===30?"left":"inside";
        cut(x,side,forces,moments,distributed,reactions).forEach((v,j)=>diagrams[["N","T","M"][j]].push({x,value:v}));
      }
    });
    const maxima = {};
    for (const name of ["N","T","M"]) {
      const candidates=[];
      intervals.forEach((part) => {
        const c=part._coefficients[name], derivative=c.slice(1).map((v,i)=>v*(i+1));
        [part.from,part.to,...roots(derivative)].forEach((x)=>{
          if(x>=part.from-1e-10&&x<=part.to+1e-10) candidates.push({x,value:c.reduce((s,v,i)=>s+v*x**i,0)});
        });
      });
      maxima[name]=candidates.reduce((best,p)=>Math.abs(p.value)>Math.abs(best.value)?p:best,{x:0,value:0});
    }
    const supportValues=supports.map((s)=> {
      const left=cut(s.x,"left",forces,moments,distributed,reactions), right=cut(s.x,"right",forces,moments,distributed,reactions);
      return { id:s.id,label:s.label,x:s.x,N_left:left[0],N_right:right[0],T_left:left[1],T_right:right[1],M_left:left[2],M_right:right[2] };
    });
    const empty=(side,x)=>({id:side,x,type:"none",rx:0,ry:0,moment:0});
    const all=[...reactions];
    const cleaned=intervals.map(({_coefficients,...item})=>item);
    return {length,beam_type:type,analysis_available:true,checks,reactions:{left:all.find(r0=>r0.id==="left")||empty("left",0),right:all.find(r0=>r0.id==="right")||empty("right",length),all},supports,support_values:supportValues,maxima,diagrams,intervals:cleaned,sign_convention:"x vers la droite, Fx vers la droite, Fy vers le haut, moments positifs dans le sens anti-horaire; N en traction, T positif vers le haut sur la partie gauche, M positif en flexion sagitante."};
  }

  function analyzeColumn(p) {
    const h=positive(p,"height_m"), K=positive(p,"effective_length_factor"), b=positive(p,"width_mm")/1000, d=positive(p,"depth_mm")/1000, E=positive(p,"E_GPa")*1e9, load=positive(p,"axial_load_kN");
    const area=b*d, inertia=Math.min(b*d**3/12,d*b**3/12), radius=Math.sqrt(inertia/area), effective=K*h, critical=Math.PI**2*E*inertia/effective**2/1000, stress=load*1000/area/1e6, ratio=load/critical;
    return result("column","Calcul simplifié d'un poteau","Poteau droit, section rectangulaire constante, charge axiale centrée et flambement élastique d'Euler. Pas de flexion, imperfections ni vérification de norme.",[
      {label:"Aire de section",value:area*1e4,unit:"cm²",formula:"A = b × h"},{label:"Inertie minimale",value:inertia*1e8,unit:"cm⁴",formula:"Imin = min(bh³, hb³) / 12"},{label:"Rayon de giration minimal",value:radius*1000,unit:"mm",formula:"imin = √(Imin / A)"},{label:"Élancement",value:effective/radius,unit:"",formula:"λ = K L / imin"},{label:"Contrainte axiale moyenne",value:stress,unit:"MPa",formula:"σ = N / A"},{label:"Charge critique d'Euler",value:critical,unit:"kN",formula:"Ncr = π² E Imin / (K L)²"},{label:"Rapport N / Ncr",value:ratio,unit:"",formula:"N / Ncr"}],
      [{label:"Stabilité élastique idéale (N < Ncr)",passed:load<critical,detail:"Comparaison indicative uniquement; elle ne remplace pas une vérification de résistance."}],
      [{title:"Effort axial de compression",kind:"line",x_label:"Hauteur z (m)",y_label:"N (kN)",points:[{x:0,y:load},{x:h,y:load}]},{title:"Charge appliquée et charge critique d’Euler",kind:"bar",unit:"kN",labels:["N appliquée","N critique"],values:[load,critical]}]);
  }

  function analyzeSlab(p) {
    const span=positive(p,"span_m"), thickness=positive(p,"thickness_mm")/1000, q=positive(p,"load_kPa",true), E=positive(p,"E_GPa")*1e9, w=q, inertia=thickness**3/12, moment=w*span**2/8, shear=w*span/2, deflection=5*w*1000*span**4/(384*E*inertia), stress=moment*1000*thickness/2/inertia/1e6;
    const points=Array.from({length:21},(_,i)=>{const x=span*i/20,v=w*(span/2-x),m=w*x*(span-x)/2,d=x===span/2?deflection:w*1000*x*(span**3-2*span*x**2+x**3)/(24*E*inertia);return{x,v,m,d:d*1000};});
    return result("slab","Calcul simplifié d'une dalle","Bande de 1 m travaillant dans une direction, simplement appuyée, charge uniformément répartie. Béton élastique linéaire; poids propre à inclure dans la charge saisie.",[
      {label:"Charge linéique sur la bande",value:w,unit:"kN/m",formula:"w = q × 1 m"},{label:"Moment fléchissant maximal",value:moment,unit:"kN·m/m",formula:"Mmax = w L² / 8"},{label:"Effort tranchant maximal",value:shear,unit:"kN/m",formula:"Vmax = w L / 2"},{label:"Contrainte de flexion élastique",value:stress,unit:"MPa",formula:"σ = M (h/2) / I"},{label:"Flèche au milieu",value:deflection*1000,unit:"mm",formula:"δmax = 5 w L⁴ / (384 E I)"},{label:"Rapport portée / flèche",value:deflection?span/deflection:null,unit:"",formula:"L / δmax"}],
      [{label:"Équilibre vertical des réactions",passed:Math.abs(2*shear-w*span)<=1e-9,detail:"Les deux réactions d'appui compensent la charge uniformément répartie."}],
      [{title:"Effort tranchant de la bande",kind:"line",x_label:"Portée x (m)",y_label:"V (kN/m)",points:points.map(p0=>({x:p0.x,y:p0.v}))},{title:"Moment fléchissant de la bande",kind:"line",x_label:"Portée x (m)",y_label:"M (kN·m/m)",points:points.map(p0=>({x:p0.x,y:p0.m}))},{title:"Flèche élastique illustrative",kind:"line",x_label:"Portée x (m)",y_label:"δ (mm)",points:points.map(p0=>({x:p0.x,y:p0.d}))}]);
  }

  function analyzeFooting(p) {
    const b=positive(p,"width_m"), l=positive(p,"length_m"), n=positive(p,"axial_load_kN"), mx=number(p,"moment_x_kNm"), my=number(p,"moment_y_kNm"), allowable=positive(p,"allowable_pressure_kPa"), ex=my/n, ey=mx/n, q0=n/(b*l);
    const pressures=[-1,1].flatMap(sx=>[-1,1].map(sy=>q0*(1+sx*6*ex/b+sy*6*ey/l))), min=Math.min(...pressures), max=Math.max(...pressures);
    return result("footing","Calcul simplifié d'une semelle","Semelle rigide rectangulaire sur sol linéaire, pressions de contact linéaires sous N, Mx et My. Sans poids propre, renforcement, poinçonnement, glissement ni réglementation géotechnique.",[
      {label:"Excentricité selon B",value:ex,unit:"m",formula:"eB = My / N"},{label:"Excentricité selon L",value:ey,unit:"m",formula:"eL = Mx / N"},{label:"Pression moyenne",value:q0,unit:"kPa",formula:"q0 = N / (B L)"},{label:"Pression minimale aux angles",value:min,unit:"kPa",formula:"q = q0 (1 ± 6eB/B ± 6eL/L)"},{label:"Pression maximale aux angles",value:max,unit:"kPa",formula:"q = q0 (1 ± 6eB/B ± 6eL/L)"},{label:"Taux de pression admissible",value:max/allowable,unit:"",formula:"qmax / qadmissible"}],
      [{label:"Contact complet (qmin ≥ 0)",passed:min>=0,detail:"Une pression minimale négative indique un décollement; le modèle linéaire de pleine assise n'est alors plus valable."},{label:"Pression maximale ≤ pression admissible",passed:max<=allowable,detail:"Comparer à une valeur géotechnique adaptée au site."}],
      [{title:"Pression linéaire aux quatre angles",kind:"bar",unit:"kPa",labels:["Angle 1","Angle 2","Angle 3","Angle 4"],values:pressures}]);
  }

  function multiply(a,b) {
    return a.map(row=>b[0].map((_,j)=>row.reduce((sum,value,i)=>sum+value*b[i][j],0)));
  }

  function frameElement(length,c,s,E,A,I) {
    const ea=E*A,ei=E*I,l=length;
    const local=[[ea/l,0,0,-ea/l,0,0],[0,12*ei/l**3,6*ei/l**2,0,-12*ei/l**3,6*ei/l**2],[0,6*ei/l**2,4*ei/l,0,-6*ei/l**2,2*ei/l],[-ea/l,0,0,ea/l,0,0],[0,-12*ei/l**3,-6*ei/l**2,0,12*ei/l**3,-6*ei/l**2],[0,6*ei/l**2,2*ei/l,0,-6*ei/l**2,4*ei/l]];
    const transform=[[c,s,0,0,0,0],[-s,c,0,0,0,0],[0,0,1,0,0,0],[0,0,0,c,s,0],[0,0,0,-s,c,0],[0,0,0,0,0,1]];
    const transpose=transform[0].map((_,i)=>transform.map(row=>row[i]));
    return {local,transform,global:multiply(transpose,multiply(local,transform))};
  }

  function analyzeFrame(p) {
    const width=positive(p,"bay_width_m"),height=positive(p,"story_height_m"),cw=positive(p,"column_width_mm")/1000,cd=positive(p,"column_depth_mm")/1000,bw=positive(p,"beam_width_mm")/1000,bd=positive(p,"beam_depth_mm")/1000,E=positive(p,"E_GPa")*1e9,hload=positive(p,"horizontal_load_kN",true)*1000,q=positive(p,"beam_load_kN_m",true)*1000;
    const nodes=[[0,0],[0,height],[width,height],[width,0]],elements=[[0,1,cw*cd,cw*cd**3/12,false],[1,2,bw*bd,bw*bd**3/12,true],[3,2,cw*cd,cw*cd**3/12,false]],size=12,K=Array.from({length:size},()=>Array(size).fill(0)),F=Array(size).fill(0),prepared=[];
    elements.forEach(([a,b,A,I,loaded])=>{const [x0,y0]=nodes[a],[x1,y1]=nodes[b],dx=x1-x0,dy=y1-y0,l=Math.hypot(dx,dy),c=dx/l,s=dy/l,mat=frameElement(l,c,s,E,A,I),dofs=[0,1,2,3,4,5].map(i=>i<3?3*a+i:3*b+i);dofs.forEach((di,i)=>dofs.forEach((dj,j)=>{K[di][dj]+=mat.global[i][j];}));let localLoad=Array(6).fill(0);if(loaded)localLoad=[0,-q*l/2,-q*l*l/12,0,-q*l/2,q*l*l/12];const globalLoad=mat.transform.map((_,i)=>mat.transform.reduce((sum,row,j)=>sum+row[i]*localLoad[j],0));dofs.forEach((d,i)=>{F[d]+=globalLoad[i];});prepared.push({dofs,local:mat.local,transform:mat.transform,load:localLoad});});
    F[6]+=hload;
    const fixed=new Set([0,1,2,9,10,11]),free=Array.from({length:size},(_,i)=>i).filter(i=>!fixed.has(i)),u=Array(size).fill(0);
    const reduced=free.map(i=>free.map(j=>K[i][j])),rhs=free.map(i=>F[i]);
    solveScaled(reduced,rhs).forEach((value,i)=>{u[free[i]]=value;});
    const residual=K.map((row,i)=>row.reduce((s,v,j)=>s+v*u[j],0)-F[i]),moments=[],ends=[];
    prepared.forEach(({dofs,local,transform,load})=>{const global=dofs.map(i=>u[i]),localU=transform.map(row=>row.reduce((s,v,j)=>s+v*global[j],0)),forces=local.map((row,i)=>row.reduce((s,v,j)=>s+v*localU[j],0)-load[i]);moments.push(Math.abs(forces[2]),Math.abs(forces[5]));ends.push(forces[2]/1000,forces[5]/1000);});
    const left=residual.slice(0,3),right=residual.slice(9,12),rx=left[0]+right[0]+hload,ry=left[1]+right[1]-q*width,rm=left[2]+right[2]+width*right[1]-hload*height-q*width**2/2;
    const checks=[["Equilibre horizontal global",rx,hload+Math.abs(left[0])+Math.abs(right[0]),"N"],["Equilibre vertical global",ry,q*width+Math.abs(left[1])+Math.abs(right[1]),"N"],["Equilibre global des moments",rm,Math.abs(left[2])+Math.abs(right[2])+Math.abs(width*right[1])+hload*height+q*width**2/2,"N.m"]].map(([label,v,scale,unit])=>({label,passed:Math.abs(v)<=1e-7*Math.max(1,scale),detail:`Somme : ${v.toPrecision(6)} ${unit}.`}));
    return result("frame","Calcul simplifié d'un portique","Portique plan à un niveau et une travée, assemblages rigides, pieds encastrés, éléments élastiques linéaires. Effort horizontal au nœud haut droit et charge uniformément répartie sur la poutre; pas d'effets du second ordre ni de vérification normative.",[
      {label:"Déplacement horizontal maximal en tête",value:Math.max(Math.abs(u[3]),Math.abs(u[6]))*1000,unit:"mm",formula:"Résolution matricielle K u = F"},{label:"Rotation en tête droite",value:u[8],unit:"rad",formula:"Rotation nodale issue du modèle de portique"},{label:"Moment d'encastrement gauche",value:left[2]/1000,unit:"kN·m",formula:"Réaction obtenue par K u − F"},{label:"Moment d'encastrement droit",value:right[2]/1000,unit:"kN·m",formula:"Réaction obtenue par K u − F"},{label:"Moment maximal aux extrémités des éléments",value:Math.max(...moments)/1000,unit:"kN·m",formula:"Efforts d'extrémité des éléments"},{label:"Réaction horizontale totale",value:(left[0]+right[0])/1000,unit:"kN",formula:"Σ Rx aux pieds"},{label:"Réaction verticale totale",value:(left[1]+right[1])/1000,unit:"kN",formula:"Σ Ry aux pieds"}],checks,[{title:"Moments fléchissants aux extrémités des barres",kind:"bar",unit:"kN·m",labels:["Poteau gauche · pied","Poteau gauche · tête","Poutre · gauche","Poutre · droite","Poteau droit · pied","Poteau droit · tête"],values:ends}]);
  }

  function solveScaled(matrix,rhs) {
    const scales=rhs.map((_,i)=>{if(matrix[i][i]<=0)throw new Error("La structure est instable : la rigidité est singulière.");return Math.sqrt(matrix[i][i]);});
    const normalized=matrix.map((row,i)=>row.map((v,j)=>v/(scales[i]*scales[j]))),values=solve(normalized,rhs.map((v,i)=>v/scales[i]));
    return values.map((v,i)=>v/scales[i]);
  }

  function analyzeWall(p) {
    const h=positive(p,"height_m"),L=positive(p,"length_m"),t=positive(p,"thickness_mm")/1000,E=positive(p,"E_GPa")*1e9,pressure=positive(p,"lateral_pressure_kPa",true),head=positive(p,"top_force_kN",true),I=t*L**3/12,W=t*L**2/6,w=pressure*L,V=head+w*h,M=head*h+w*h*h/2,deflection=head*1000*h**3/(3*E*I)+w*1000*h**4/(8*E*I),stress=M*1000/W/1e6;
    const points=Array.from({length:21},(_,i)=>{const z=h*i/20,r=h-z,v=head+w*r,m=head*r+w*r*r/2,d=head*1000*z*z*(3*h-z)/(6*E*I)+w*1000*z*z*(6*h*h-4*h*z+z*z)/(24*E*I);return{z,v,m,d:d*1000};});
    return result("wall","Calcul simplifié d'un voile","Voile en console encastrée à la base, section rectangulaire constante, charge latérale uniforme et effort en tête. Analyse élastique linéaire sans fissuration, ferraillage ni norme.",[
      {label:"Effort tranchant à la base",value:V,unit:"kN",formula:"V = H + p L h"},{label:"Moment à la base",value:M,unit:"kN·m",formula:"M = H h + p L h² / 2"},{label:"Contrainte élastique maximale",value:stress,unit:"MPa",formula:"σ = M / W"},{label:"Déplacement en tête",value:deflection*1000,unit:"mm",formula:"δ = H h³/(3EI) + w h⁴/(8EI)"},{label:"Inertie dans le plan",value:I*1e8,unit:"cm⁴",formula:"I = t L³ / 12"}],
      [{label:"Équilibre des efforts latéraux",passed:Math.abs(V-(head+w*h))<=1e-9,detail:"L'effort tranchant à la base reprend la force en tête et la pression répartie."}],
      [{title:"Effort tranchant le long du voile",kind:"line",x_label:"Hauteur z (m)",y_label:"V (kN)",points:points.map(p0=>({x:p0.z,y:p0.v}))},{title:"Moment fléchissant le long du voile",kind:"line",x_label:"Hauteur z (m)",y_label:"M (kN·m)",points:points.map(p0=>({x:p0.z,y:p0.m}))},{title:"Déplacement latéral élastique",kind:"line",x_label:"Hauteur z (m)",y_label:"δ (mm)",points:points.map(p0=>({x:p0.z,y:p0.d}))}]);
  }

  function analyzeBracing(p) {
    const width=positive(p,"bay_width_m"),height=positive(p,"story_height_m"),area=positive(p,"brace_area_mm2")*1e-6,E=positive(p,"E_GPa")*1e9,load=positive(p,"horizontal_load_kN",true),length=Math.hypot(width,height),c=width/length,N=load/c,stress=N*1000/area/1e6,extension=N*1000*length/(E*area),drift=extension/c;
    return result("bracing","Calcul simplifié d'un contreventement","Une diagonale unique reprend le cisaillement horizontal par traction axiale. Nœuds articulés et comportement élastique; pas de flambement en compression, assemblages ni vérification de norme.",[
      {label:"Longueur de la diagonale",value:length,unit:"m",formula:"L = √(B² + h²)"},{label:"Effort axial dans la diagonale",value:N,unit:"kN",formula:"N = V / cos(θ)"},{label:"Contrainte axiale",value:stress,unit:"MPa",formula:"σ = N / A"},{label:"Allongement de la diagonale",value:extension*1000,unit:"mm",formula:"ΔL = N L / (E A)"},{label:"Déplacement horizontal estimé",value:drift*1000,unit:"mm",formula:"δ = ΔL / cos(θ)"}],
      [{label:"Équilibre horizontal de la diagonale",passed:Math.abs(N*c-load)<=1e-9,detail:"La composante horizontale de l'effort axial reprend le cisaillement appliqué."}],
      [{title:"Effort axial dans la diagonale tendue",kind:"line",x_label:"Position le long de la diagonale (m)",y_label:"N (kN)",points:[{x:0,y:N},{x:length,y:N}]},{title:"Déplacement horizontal estimé par étage",kind:"line",x_label:"Hauteur z (m)",y_label:"δ (mm)",points:[{x:0,y:0},{x:height,y:drift*1000}]}]);
  }

  function analyzeRetaining(p) {
    const h=positive(p,"height_m"),gamma=positive(p,"soil_unit_weight_kN_m3"),angle=number(p,"friction_angle_deg"),surcharge=positive(p,"surcharge_kPa",true),width=positive(p,"base_width_m"),weight=positive(p,"wall_weight_kN_m"),lever=positive(p,"weight_lever_arm_m"),mu=positive(p,"base_friction_coefficient",true);
    if(angle<0||angle>=90)throw new Error("L'angle de frottement doit être compris entre 0 et 90 degrés.");
    if(lever>=width)throw new Error("Le bras de levier du poids doit être inférieur à la largeur de base.");
    const ka=Math.tan((45-angle/2)*Math.PI/180)**2,push=ka*(gamma*h*h/2+surcharge*h),overturn=ka*(gamma*h**3/6+surcharge*h*h/2),stabilizing=weight*lever,fsOver=overturn?stabilizing/overturn:null,fsSlide=push?mu*weight/push:null,resultant=lever-overturn/weight,e=resultant-width/2,q0=weight/width,qmax=q0*(1+6*Math.abs(e)/width),qmin=q0*(1-6*Math.abs(e)/width),points=Array.from({length:21},(_,i)=>({x:h*i/20,y:ka*(gamma*h*i/20+surcharge)}));
    return result("retaining","Calcul simplifié d'un mur de soutènement","Mur poids par mètre de longueur, remblai horizontal, poussée active de Rankine, sans nappe, cohésion ni butée. Les facteurs calculés sont indicatifs et ne sont pas des critères réglementaires.",[
      {label:"Coefficient de poussée active Ka",value:ka,unit:"",formula:"Ka = tan²(45° − φ/2)"},{label:"Poussée horizontale totale",value:push,unit:"kN/m",formula:"P = Ka (γ h²/2 + q h)"},{label:"Moment de renversement au pied",value:overturn,unit:"kN·m/m",formula:"Mot = Ka (γ h³/6 + q h²/2)"},{label:"Facteur de sécurité au renversement",value:fsOver,unit:"",formula:"FS = W x / Mot"},{label:"Facteur de sécurité au glissement",value:fsSlide,unit:"",formula:"FS = μ W / P"},{label:"Excentricité de la résultante",value:e,unit:"m",formula:"e = xresultante − B / 2"},{label:"Pression maximale sous base",value:qmax,unit:"kPa",formula:"qmax = W/B (1 + 6|e|/B)"},{label:"Pression minimale sous base",value:qmin,unit:"kPa",formula:"qmin = W/B (1 − 6|e|/B)"}],
      [{label:"Résultante dans le tiers central de la base",passed:Math.abs(e)<=width/6,detail:"Si cette condition échoue, la formule linéaire indique une zone en traction; une analyse de contact partiel est nécessaire."}],
      [{title:"Pression latérale active du remblai",kind:"line",x_label:"Profondeur z depuis le terrain (m)",y_label:"p (kPa)",points},{title:"Pressions indicatives sous la base",kind:"bar",unit:"kPa",labels:["q minimale","q maximale"],values:[qmin,qmax]}]);
  }

  function analyzeComponent(data) {
    if(!data||typeof data!=="object"||Array.isArray(data))throw new Error("La requête doit contenir un objet JSON.");
    if(!data.parameters||typeof data.parameters!=="object"||Array.isArray(data.parameters))throw new Error("Les paramètres du calcul sont invalides.");
    const calculators={column:analyzeColumn,slab:analyzeSlab,footing:analyzeFooting,frame:analyzeFrame,wall:analyzeWall,bracing:analyzeBracing,retaining:analyzeRetaining};
    if(typeof data.type!=="string"||!calculators[data.type])throw new Error("Type d'élément inconnu.");
    return calculators[data.type](data.parameters);
  }

  const api = { analyzeBeam, analyzeComponent };
  root.StructuraAnalysis = api;
  if (typeof module !== "undefined" && module.exports) module.exports = api;
}(globalThis));
