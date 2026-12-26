import { TR } from './tracks.js';
import t01 from '../sims/t01_mech.js';
import t02 from '../sims/t02_rot.js';
import t03 from '../sims/t03_grav.js';
import t04 from '../sims/t04_wave.js';
import t05 from '../sims/t05_opt.js';
import t06 from '../sims/t06_fluid.js';
import t07 from '../sims/t07_therm.js';
import t08 from '../sims/t08_elec.js';
import t09 from '../sims/t09_mag.js';
import t10 from '../sims/t10_st.js';
import t11 from '../sims/t11_qm.js';
import t12 from '../sims/t12_nuc.js';
import t13 from '../sims/t13_cm.js';
import x01 from '../sims/x01_mech.js';
import x02 from '../sims/x02_rotgrav.js';
import x03 from '../sims/x03_waveopt.js';
import x04 from '../sims/x04_opt2.js';
import x05 from '../sims/x05_fluid.js';
import x06 from '../sims/x06_cx.js';
import x07 from '../sims/x07_cx2.js';
// 파일별 기본 분야. 개념 객체에 tr을 적으면 그 분야로 옮긴다.
const M = [['mech', t01], ['rot', t02], ['grav', t03], ['wave', t04], ['opt', t05], ['fluid', t06], ['therm', t07], ['elec', t08], ['mag', t09], ['st', t10], ['qm', t11], ['nuc', t12], ['cm', t13],
  ['mech', x01], ['grav', x02], ['wave', x03], ['opt', x04], ['fluid', x05], ['cx', x06], ['cx', x07]];
const MOVE = { 'double-pendulum': 'cx', 'hr-diagram': 'co', friedmann: 'co' };
const ALL = M.flatMap(([k, a]) => a.map((c) => { c.tr = MOVE[c.id] || c.tr || k; return c; }));
export const CON = TR.flatMap((t) => ALL.filter((c) => c.tr === t.id).sort((x, y) => x.lv - y.lv));
export const BY = Object.fromEntries(CON.map((c) => [c.id, c]));
