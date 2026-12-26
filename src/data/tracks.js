export const LV = [null, { n: '중학교', s: '중', d: '현상과 비례 관계' }, { n: '고등학교', s: '고', d: '수식으로 쓰는 모형' }, { n: '대학교', s: '대', d: '미분방정식과 일반 원리' }, { n: '대학원', s: '원', d: '대칭성, 장, 창발' }];
export const TR = [
  ['mech', '힘과 운동', 'mechanics'], ['rot', '회전', 'rotation'], ['grav', '중력과 궤도', 'gravitation'], ['wave', '진동과 파동', 'oscillations and waves'], ['opt', '빛', 'optics'],
  ['fluid', '유체', 'fluids'], ['cx', '혼돈과 복잡계', 'chaos and complex systems'], ['therm', '열과 통계', 'thermal and statistical physics'], ['elec', '전기와 회로', 'electricity'], ['mag', '자기와 전자기파', 'magnetism and electromagnetic waves'],
  ['st', '시간과 공간', 'relativity'], ['co', '별과 우주', 'astrophysics and cosmology'], ['qm', '양자', 'quantum physics'], ['nuc', '원자핵과 입자', 'nuclear and particle physics'], ['cm', '고체와 물질', 'condensed matter'],
].map(([id, t, en]) => ({ id, t, en }));
