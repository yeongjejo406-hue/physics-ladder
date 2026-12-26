# 물리 사다리

중학교, 고등학교, 대학교, 대학원 네 단계로 같은 물리 현상을 다시 배우는 시뮬레이션 웹앱이다. 앞 단계의 모형이 어디서 깨지는지 확인하고, 다음 단계가 무엇을 고쳤는지 직접 조작한다.

- 15개 분야, 시뮬레이션 172개, 용어 609개
- IB Physics(2025년 첫 평가) 24개 소단원별 요약과 관련 시뮬레이션 연결
- 다크·라이트 모드, 휴대폰·태블릿·PC, 설치와 오프라인 사용
- 서버와 계정이 없다. ‘설명할 수 있음’ 표시는 사용자의 기기에만 저장된다.

물리 개념의 개수는 정해져 있지 않으므로 대표 개념을 골라 담았다. 화면의 값은 측정값이라고 밝힌 것(배경복사 봉우리의 위치, 입자의 질량 등)을 빼면 모두 모형으로 계산한 것이다.

## 실행과 빌드

```sh
npm install
pip install fonttools brotli
node build.mjs          # dist/ (배포용), build/single/physics-ladder.html (파일 하나로 된 판)
```

`build.mjs`는 아이콘을 만들 때 `sharp`를, `test/ui.test.mjs`와 `test/shots.mjs`는 `playwright`를 쓴다.

## 점검

```sh
node test/physics.test.mjs   # 계산을 해석해, 보존량, 알려진 값과 비교
node test/physics2.test.mjs  # 같은 점검. 분야 이름을 주면 그 분야만 (예: qm)
node test/ui.test.mjs        # 설정과 조작, 끌기, 링크, 검색, 오프라인
node test/overflow.mjs 412   # 휴대폰 폭보다 넓은 수식 찾기
```

## 구조

| 위치 | 내용 |
| --- | --- |
| `src/sims/` | 분야별 시뮬레이션과 설명 |
| `src/data/ib.js` | IB 소단원별 개념 요약 |
| `src/core/` | 화면 그리기, 실행기, 수치 계산, 본문 변환 |
| `src/app.js`, `src/style.css` | 화면 구성 |
| `tools/fonts.py` | 쓰는 글자만 담은 글꼴 만들기 |

새 개념은 `src/sims/`의 배열에 항목 하나를 더하면 첫 화면, 검색, 용어, IB 단원에 함께 나타난다.

## 포함된 공개 소프트웨어

- [KaTeX](https://katex.org/) (MIT)
- IBM Plex Sans, IBM Plex Sans KR에서 쓰는 글자만 남긴 수정본 (SIL Open Font License 1.1)

전문은 배포본의 `licenses.txt`에 있다.
