# 5~10차원 단위거리 회피 집합의 밀도 상계와 색칠수 하한 — 고정점 3점 완화

작성일 2026-12-28 (KST). 계산과 문서 작성에 AI Assistant를 사용함.
상태: 기계 검증된 인증서 (검증기 1개). 수학자 검토는 받지 않음. 독립 검토 범위는 아래 "한계와 주의"에 적었다.

**먼저 읽을 것.** 색칠수 하한은 Davies의 정리 1.1 (d ≥ 5에서 χ(ℝᵈ) = χ_m(ℝᵈ))에 기댄다. 이 정리는 논문을 읽고 받아들였을 뿐 따로 검증하지 않았다.

## 결과

| d | Davies 2026-10의 m₁ 상한 | **이 레포의 m₁ 상한** | Davies의 χ ≥ | **이 레포의 χ ≥** | 검증 출력 |
|---|---|---|---|---|---|
| 5 | 0.042234949 | **0.0353500992** | 24 | **29** | `verify_d5.txt` |
| 6 | 0.019296807 | **0.0168920130** | 52 | **60** | `verify_d6.txt` |
| 7 | 0.010261216 | **0.0088263407** | 98 | **114** | `verify_d7.txt` |
| 8 | 0.0057762907 | **0.0049874564** | 174 | **201** | `verify_d8.txt` |
| 9 | 0.0028018974 | **0.0025431103** | 357 | **394** | `verify_d9.txt` |
| 10 | 0.0013718654 | **0.0012266238** | 729 | **816** | `verify_d10.txt` |

m₁(ℝᵈ) = 거리 1을 피하는 가측집합의 최대 상밀도. χ ≥ ⌈1/상한⌉ 이고, d ≥ 5에서는 Davies 정리 1.1에 의해 보통 색칠수 χ(ℝᵈ)의 하한이 된다.

비교용 다른 값 (원문 검증 안 함, truth-mines 저장소 README와 선행 연구 메모에서 옮김):

| d | truth-mines (Lean) | Crocker (Zenodo 23452776, 2026-10-18) |
|---|---|---|
| 6 | 55 | 54 |
| 7 | 0.009144 (110) | 0.0093374777 (108) |
| 8 | 0.0050745 (198) | 0.005575404229 (180) |
| 10 | 0.0013175 (760) | 0.0013239902 (756) |

d = 5, 9는 두 출처 모두 값이 없었다.

## 방법

Davies의 정리 8.1 증명처럼, 거리 1을 피하는 가측집합을 "1 근처의 열린 거리 구간을 피하는 주기적 콤팩트 집합 K"로 바꿔도 밀도 상한은 같다.
K의 밀도를 δ, 자기상관을 F라 하고 회전 평균 φ(r) = δ + ∫ Ω(rt) dμ(t) (μ ≥ 0, 질량 1 − δ)를 쓴다. 제약은 다음과 같다.

1. **Davies의 2점 제약** (`system.py`): φ(1) = 0, r = 1에서 φ의 1~⌊(d−1)/2⌋차 도함수 = 0.
2. **고정점 3점 완화** (`system.py`): K의 점 하나(앵커)를 고정하고 반지름 r_i, r_j 구면 위 두 점의 조건부 삼중 밀도 m_ij(c)를
   정규화 Gegenbauer 다항식으로 전개 (m_ij(c) = Σ h_l M_l[i,j] P_l(c)). 모드별 양의 준정부호, 대각 부등식 Σ h_l M_l[i,i] ≤ φ(r_i),
   차수 K = 12 Bernstein 다항식으로 시험한 부등식 0 ≤ m ≤ φ_i, φ_j, φ(|x−y|)와 m ≥ φ_i + φ_j − 1, Bessel 다리
   (F(x−y) − T(x,y)가 양의 준정부호 핵이고 반지름 1 구면에서 T = 0). 앵커에서 거리 1보다 먼 반지름(1.1~1.6)이 효과의 핵심이다.
3. **SOS 모멘트 행렬** (`system2.py`): 위 다섯 점별 부등식의 각 차이 함수 w ≥ 0에 대해
   ∫ w q_a q_b dσ, ∫ w (1 − c²) q_a q_b dσ가 양의 준정부호 (차수 D = 24 ≤ L이라 절단 오차 없음). 쌍대로 보면 차수 D의 음이 아닌
   다항식 전체(Lukács 표현)로 점별 부등식을 시험하는 것과 같다.
4. **삼각 부등식** (`system2.py`, cfg `"tri": true`): 격자 r ∈ {1/20, …, 3}에서 c = a + b, c = b − a 인 φ(a) + φ(b) − φ(c) ≤ 1.
5. **일직선 3점 부등식** (`system.py`의 `tri` 목록, cfg `"col"`): φ(a) + φ(b) − φ(a + b) ≤ 1.
   증명: n = 1_K(x) − 1_K(x + au) + 1_K(x + (a+b)u)는 정수라 n(n − 1) ≥ 0, x와 방향 u에 대해 평균.
   a = b는 Crocker의 2f(a) − f(2a) ≤ 1, 일반 a, b는 truth-mines의 Lean 패키지에서 쓰였다.

차원별 인증서의 설정 (정확한 값은 각 인증서의 `cfg`와 `configs/`):

| d | 반지름 수 | L | SOS D | 삼각 | 일직선 부등식 | T | η | 설정 파일 |
|---|---|---|---|---|---|---|---|---|
| 5 | 17 | 24 | 24 | 있음 | 없음 | 1500 | 2e-7 | `configs/d5.json` |
| 6 | 17 | 24 | 24 | 있음 | 없음 | 1000 | 2e-7 | `configs/d6.json` |
| 7 | 17 | 24 | 24 | 있음 | 400개 (격자 1/100) | 1500 | 1e-6 | `configs/d7_A.json` |
| 8 | 21 | 24 | 24 | 있음 | 400개 (격자 1/100) | 1500 | 2e-6 | `configs/d8_D.json` |
| 9 | 17 | 24 | 24 | 있음 | 없음 | 2000 | 1e-7 | `configs/d9.json` |
| 10 | 17 | 24 | 24 | 있음 | 700개 (격자 1/100, 1/200) | 2000 | 2e-7 | `configs/d10_A.json` |

반지름 17개: 1/40, 1/20, 3/40, 1/10, 1/5, 3/10, 2/5, 1/2, 3/5, 7/10, 4/5, 9/10, 11/10, 6/5, 13/10, 7/5, 8/5.
d = 8의 21개는 여기서 1/40, 1/20을 빼고 1/4, 13/20, 3/4, 17/20, 19/20, 21/20을 넣은 것이다.
d = 5, 6, 9 인증서에는 일직선 부등식을 넣지 않았다.

### 쌍대 인증서와 검증 (verify.py)

승수 y(등식), λ ≥ 0(부등식), Z ≻ 0(행렬, SOS 블록 포함)로 S = Σ y·식 + Σ λ·식 − Σ ⟨Z, 행렬⟩ ≤ 0을 만들고
S = C0 + G_δ δ + Σ G_v M_v + ∫ g(t) dμ 로 전개한다. 검증기는

1. 모든 Z가 양의 정부호임을 유리수 LDLᵀ로 확인,
2. C0, G_δ, G_v를 정확한 유리수로 계산, |M_l[i,j]| ≤ 1/h_l 로 잔차를 처리,
3. 모든 t > 0에서 g(t) ≥ −η 를 공 산술(python-flint)로 증명: [0, T]는 2차 Taylor 구간 덮기(공 위 Bessel 값은 평균값 정리와
   |J_μ(x)| ≤ min((x/2)^μ/Γ(μ+1), 1)로 감쌈), [T, ∞)는 Nicholson 공식(μ > 1/2에서 x(J_μ² + Y_μ²)가 감소), 홀수 d의 최고차 도함수 항은
   반정수 Bessel 함수의 닫힌 식(DLMF 10.49.2),
4. δ ≤ (−C0 + Σ|G_v|/h_l + η)/G_δ 를 내고 χ ≥ ⌈1/상한⌉ 을 계산한다.

일직선 부등식은 δ와 Ω(at), Ω(bt), Ω((a+b)t) 항만 가진 보통의 부등식이라 검증기에 따로 코드가 필요 없다.

## 검증

필요: Python 3, python-flint. 인증서 하나당 단일 코어로 약 30~65분.

```
python3 verify.py cert_d5.json
python3 verify.py cert_d10.json
```

마지막 줄 (각 `verify_d*.txt`와 같음):

```
RESULT: d = 5: m1(R^5) <= exact <= 0.0353500992 ; chi(R^5) = chi_m(R^5) >= 29
RESULT: d = 6: m1(R^6) <= exact <= 0.0168920130 ; chi(R^6) = chi_m(R^6) >= 60
RESULT: d = 7: m1(R^7) <= exact <= 0.0088263407 ; chi(R^7) = chi_m(R^7) >= 114
RESULT: d = 8: m1(R^8) <= exact <= 0.0049874564 ; chi(R^8) = chi_m(R^8) >= 201
RESULT: d = 9: m1(R^9) <= exact <= 0.0025431103 ; chi(R^9) = chi_m(R^9) >= 394
RESULT: d = 10: m1(R^10) <= exact <= 0.0012266238 ; chi(R^10) = chi_m(R^10) >= 816
```

환경 변수 `TT`로 덮기 구간 끝 T를 바꿀 수 있다 (기본은 인증서 `cfg`의 `T`).

## 파일

| 파일 | 내용 |
|---|---|
| `system.py` | Davies 제약, 고정점 3점 완화, 일직선 부등식 (정확한 유리수). 첫머리에 각 제약의 타당성 설명 |
| `system2.py` | SOS 모멘트 행렬 제약과 삼각 부등식, cfg `"col"`의 일직선 부등식을 `system.py`에 넘김 |
| `verify.py` | 검증기 |
| `cert_d5.json` ~ `cert_d10.json` | 인증서: 승수 (유리수 문자열)와 설정 |
| `verify_d5.txt` ~ `verify_d10.txt` | 검증 실행 출력 |
| `configs/` | 인증서를 만든 탐색 설정 |
| `search/` | 승수를 찾은 코드 (증명에는 쓰이지 않음): `search.py` (Clarabel), `mkcert.py` (반올림), `loop.sh`, `loop2.sh` (위반점 추가 반복) |

재현 (탐색에는 numpy, scipy, cvxpy, clarabel 필요):
- d = 5, 6, 9: `cd search && bash loop.sh ../configs/d6.json d6 4` 다음 `python3 mkcert.py d6.pkl cert.json 2e-7`, 인증서 `cfg`에 `"T"`를 넣는다.
- d = 7, 8, 10: `cd search && bash loop2.sh d7A ../configs/d7_A.json 4` 다음 `python3 mkcert.py d7A_it4.pkl cert.json 1e-6`
  (d = 10은 `d10A_it2.pkl`, η = 2e-7; d = 8은 `bash loop2.sh d8D ../configs/d8_D.json 3` 다음 `d8D_it2.pkl`, η = 2e-6). 설정의 `"T"`가 인증서로 넘어간다.
- 반지름 17개 설정은 반복당 9~17분, 메모리 6~8 GB, 21개는 약 10.5 GB가 든다.

## 한계와 주의

- 색칠수 하한은 Davies 정리 1.1과 정리 8.1의 환원에 기댄다. 따로 검증하지 않았다.
- 검증기는 하나다. 검증기와 고정점 3점 완화는 독립 검토 2회, 일직선 부등식 구현은 독립 검토 1회를 받았고 건전성 오류는 없었다.
  SOS 모멘트 행렬, 삼각 부등식, 그리고 여섯 인증서는 독립 검토를 받지 않았다.
- 탐색 풀이기는 "optimal_inaccurate"로 끝나는 경우가 있었지만, 표에는 정확한 검증기를 통과한 인증서 값만 적었다.
- η는 상한에 그대로 더해져 있다.
- 매개변수(L, 반지름 수)를 더 키우면 더 내려갈 가능성이 크다. 메모리(약 15 GB)가 실제 한계였다.

---

## English

**Upper bounds on m₁(ℝᵈ) and lower bounds on χ(ℝᵈ) for d = 5…10 — anchored three-point relaxation.**
Dated 2026-12-28 (KST). AI Assistant was used for the computations and the write-up.
Status: machine-checked certificates (one verifier). No review by a mathematician.

| d | Davies 2026-10 bound on m₁ | **this repository** | Davies χ ≥ | **this repository χ ≥** |
|---|---|---|---|---|
| 5 | 0.042234949 | **0.0353500992** | 24 | **29** |
| 6 | 0.019296807 | **0.0168920130** | 52 | **60** |
| 7 | 0.010261216 | **0.0088263407** | 98 | **114** |
| 8 | 0.0057762907 | **0.0049874564** | 174 | **201** |
| 9 | 0.0028018974 | **0.0025431103** | 357 | **394** |
| 10 | 0.0013718654 | **0.0012266238** | 729 | **816** |

Other recent values (not checked against the originals): truth-mines (Lean) d = 6: 55, d = 7: 0.009144 (110), d = 8: 0.0050745 (198), d = 10: 0.0013175 (760);
Crocker d = 6: 54, d = 7: 0.0093374777 (108), d = 8: 0.005575404229 (180), d = 10: 0.0013239902 (756).

*Method.* To Davies' radial derivative constraints (arXiv:2610.12301, Theorem 8.1) we add an anchored three-point semidefinite relaxation
(conditional triple densities on shells around a point of the set, Gegenbauer modes, Bernstein-tested Boolean inequalities, a Bessel "bridge"),
moment-matrix (sum-of-squares, Lukács) forms of degree 24 of the five pointwise Boolean inequalities, rotation-averaged triangle inequalities
φ(a) + φ(b) − φ(c) ≤ 1 on a grid, and (for d = 7, 8, 10) the collinear three-point inequalities φ(a) + φ(b) − φ(a + b) ≤ 1.
The dual certificates are checked in exact rational and ball arithmetic (python-flint): positive definiteness by rational LDLᵀ,
the nonnegativity g(t) ≥ −η for all t > 0 by a second-order Taylor interval covering on [0, T] and Nicholson's formula on [T, ∞).
With Davies' Theorem 1.1 (χ(ℝᵈ) = χ_m(ℝᵈ) for d ≥ 5) the bounds give lower bounds for the ordinary chromatic number.

*Verify.* `python3 verify.py cert_d7.json` (needs Python 3 and python-flint; about 30–65 minutes per certificate on one core).
The last line of each run is shown in the Korean section above and in `verify_d*.txt`.

*Caveats.* The chromatic-number bounds rely on Davies' Theorems 1.1 and 8.1, which we accepted without separate verification.
There is one verifier. The verifier and the anchored three-point relaxation had two independent reviews and the collinear inequality one;
the SOS moment matrices, the triangle inequalities and the six certificates have not been independently reviewed.

## 인용 / References

- J. Davies, Measurable obstructions for unmeasurable colourings, arXiv:2610.12301.
- C. Crocker, Improved density bounds for sets avoiding distance 1 in ℝᵈ, d = 6 to 23: certificates and checkers, Zenodo doi:10.5281/zenodo.23452776 (2026-10-18).
- truth-mines, Lean 4 packages UnitDistanceDensity7D, UnitDistanceDensity8D, UnitDistanceDensity10D, https://github.com/tomato414941/truth-mines.
- K. T. Wong, The measurable chromatic number of three-dimensional Euclidean space is at least eight, arXiv:2612.19123; Zenodo doi:10.5281/zenodo.24761764 (고정점 구면 방식의 출처 / source of the anchored-sphere approach).
- C. Bachoc, A. Passuello, A. Thiery, The density of sets avoiding distance 1 in Euclidean space, DCG 53 (2015).
- F. M. de Oliveira Filho, F. Vallentin, JEMS 12 (2010); C. Bachoc, F. Vallentin, JAMS 21 (2008).
- F. Lukács (representation of nonnegative polynomials); DLMF 10.49.2; G. N. Watson, A Treatise on the Theory of Bessel Functions, §13.74 (Nicholson).
