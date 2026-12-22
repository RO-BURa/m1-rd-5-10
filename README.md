# 5~10차원 단위거리 회피 집합의 밀도 상계와 색칠수 하한 — 고정점 3점 완화

작성일 2026-12-22 (KST). 계산과 문서 작성에 AI Assistant를 사용함.
상태: 기계 검증된 인증서 (검증기 1개, 독립 코드 검토 2회). 수학자 검토는 받지 않음.

**먼저 읽을 것.**
- 색칠수 하한은 Davies의 정리 1.1 (d ≥ 5에서 χ(ℝᵈ) = χ_m(ℝᵈ))에 기댄다. 이 정리는 논문을 읽고 받아들였을 뿐 따로 검증하지 않았다.
- 두 번째 독립 검토는 현재 검증기 코드와 반지름 8개 인증서(`older/`)를 대상으로 했다. 지금 표에 있는 큰 설정 인증서(d = 6~10)는
  같은 검증기로 직접 돌려 통과했지만, 독립 검토 쪽에서 다시 돌려 보지는 않았다.

*English summary.* We add an anchored three-point semidefinite relaxation (conditional triple densities on shells around
a point of the set, Gegenbauer modes, Bernstein-tested Boolean inequalities, a Bessel "bridge") to Davies' radial
derivative constraints (arXiv:2610.12301, Theorem 8.1) and certify the dual in exact rational and ball arithmetic.
Combined with Davies' Theorem 1.1 (chi(R^d) = chi_m(R^d) for d >= 5) this raises the lower bounds for chi(R^d).

## 결과

| d | Davies 2026-10의 m₁ 상한 | 이 묶음의 m₁ 상한 | Davies의 χ ≥ | 이 묶음의 χ ≥ | 검증 출력 |
|---|---|---|---|---|---|
| 5 | 0.042234949 | **0.0382655250** | 24 | **27** | `verify_d5.txt` |
| 6 | 0.019296807 | **0.0179117049** | 52 | **56** | `verify_d6.txt` |
| 7 | 0.010261216 | **0.0094010586** | 98 | **107** | `verify_d7.txt` |
| 8 | 0.0057762907 | **0.0053132734** | 174 | **189** | `verify_d8.txt` |
| 9 | 0.0028018974 | **0.0027122232** | 357 | **369** | `verify_d9.txt` |
| 10 | 0.0013718654 | **0.0013493498** | 729 | **742** | `verify_d10.txt` |

m₁(ℝᵈ) = 거리 1을 피하는 가측집합의 최대 상밀도. χ ≥ ⌈1/상한⌉ 이고, d ≥ 5에서는 Davies 정리 1.1에 의해 보통 색칠수와 가측 색칠수가 같으므로
보통 색칠수 χ(ℝᵈ)의 하한이 된다.

## 방법

Davies의 정리 8.1 증명처럼, 거리 1을 피하는 가측집합을 "1 근처의 열린 거리 구간을 피하는 주기적 콤팩트 집합 K"로 바꿔도 밀도 상한은 같다.
K의 밀도를 δ, 자기상관을 F, 삼중 밀도를 T(x, y)라 하고 회전 평균을 취한다.

- φ(r) = (|x| = r 위 F의 평균)/δ = δ + ∫ Ω(rt) dμ(t), μ ≥ 0, μ의 질량 = 1 − δ (F의 푸리에 계수).
- 2점 제약 (Davies): φ(1) = 0, 그리고 φ의 r = 1에서의 1~J차 도함수 = 0, J = ⌊(d−1)/2⌋ (F가 단위구 주변 고리에서 0이므로).
  Davies의 인증서는 이 제약만 쓴 LP의 쌍대이며, 우리 LP 재계산(`search/lp1.py`)에서 그 함수족 안에서는 이미 최적이었다.
- 3점 제약 (이 묶음): K의 점 하나(앵커)를 고정하고 반지름 r_i, r_j 구면 위 두 점의 조건부 삼중 밀도 m_ij(c)를
  정규화 Gegenbauer 다항식으로 전개 (m_ij(c) = Σ h_l M_l[i,j] P_l(c)).
  - 모드별 양의 준정부호 (l = 0은 [[1, φ],[φ, M_0]]),
  - 대각: Σ_{l≤L} h_l M_l[i,i] ≤ φ(r_i) (생략된 항이 모두 ≥ 0이라 꼬리 항 없이 엄밀),
  - Bernstein 다항식(차수 K)으로 시험한 부등식 0 ≤ m ≤ φ_i, φ_j, φ(|x−y|) 와 m ≥ φ_i + φ_j − 1,
  - Bessel 다리: F(x−y) − T(x,y)가 양의 준정부호 핵이고, 반지름 1 구면에서는 T = 0.
  - d = 6~9: 반지름 12개 (1/10, 1/5, …, 4/5, 11/10, 6/5, 7/5, 8/5), L = 16, K = 12.
  - d = 10: 반지름 10개 (3/20, 1/4, 7/20, 9/20, 11/20, 13/20, 4/5, 11/10, 13/10, 3/2), L = 14, K = 12.
  - d = 5: 반지름 8개 (3/20, 3/10, 9/20, 3/5, 4/5, 11/10, 13/10, 3/2), L = 12, K = 10 (큰 설정은 26.6으로 27을 넘지 못함).
  - 처음 만든 반지름 8개 인증서(d = 6~10)는 `older/`에 있다 (χ ≥ 55, 104, 186, 364, 733).
  - 핵심: 앵커에서 거리 1보다 먼 반지름(1.1~1.5)을 넣어야 효과가 났다. 0.75 이하 반지름만 쓰면 Davies 값에서 움직이지 않았다.

### 쌍대 인증서와 검증 (verify.py)

승수 y(등식), λ ≥ 0(부등식), Z ≻ 0(행렬)로 S = Σ y·식 + Σ λ·식 − Σ ⟨Z, 행렬⟩ ≤ 0을 만들고
S = C0 + G_δ δ + Σ G_v M_v + ∫ g(t) dμ 로 전개한다. 검증기는

1. 모든 Z가 양의 정부호임을 유리수 LDLᵀ로 확인,
2. C0, G_δ, G_v를 정확한 유리수로 계산, |M_l[i,j]| ≤ 1/h_l 로 잔차를 처리,
3. 모든 t > 0에서 g(t) ≥ −η 를 공 산술(python-flint)로 증명:
   [0, T]는 2차 Taylor 구간 덮기(중점의 g, g′와 구간 위 g″의 공 포함; 공 위 Bessel 값은 평균값 정리와 |J_μ(x)| ≤ min((x/2)^μ/Γ(μ+1), 1)로 감쌈), [T, ∞)는 Nicholson 공식(μ > 1/2에서 x(J_μ² + Y_μ²)가 감소)으로 각 항을 위에서 누르고,
   홀수 d에서는 감쇠하지 않는 최고차 도함수 항을 반정수 Bessel 함수의 닫힌 식(DLMF 10.49.2)으로 정확히 처리,
4. δ ≤ (−C0 + Σ|G_v|/h_l + η)/G_δ 를 내고 χ ≥ ⌈1/상한⌉ 을 계산한다.

## 검증

필요: Python 3, python-flint. 차원당 3~25분.

```
python3 verify.py cert_d10.json
```

마지막 줄: `RESULT: d = 10: m1(R^10) <= ... ; chi(R^10) = chi_m(R^10) >= 742`.

## 파일

| 파일 | 내용 |
|---|---|
| `system.py` | 완화 문제의 제약 (정확한 유리수). 각 제약의 타당성은 파일 첫머리 설명 참고 |
| `verify.py` | 검증기 |
| `cert_d5.json` ~ `cert_d10.json` | 승수 (유리수 문자열)와 설정 |
| `verify_d*.txt` | 검증 실행 출력 |
| `configs/` | 탐색 설정 |
| `older/` | 앞선 작은 설정의 인증서와 검증 출력 |
| `search/` | 승수를 찾은 코드 (증명에는 쓰이지 않음): `search.py` (Clarabel), `mkcert.py` (반올림), `loop.sh`, 시험용 `lp1.py`, `lp2.py`, `primal.py`, `sdp3.py` |

재현: `cd search && bash loop.sh TAG ../configs/d10_b.json` 다음 `python3 mkcert.py TAG.pkl cert.json ETA`. 쓴 설정: d = 5 `d5_c`, d = 6~9 `d*_big`, d = 10 `d10_b`. 탐색에는 numpy, scipy, cvxpy, clarabel이 필요하다.

## 한계와 주의

- 색칠수 하한은 Davies 정리 1.1 (d ≥ 5에서 χ(ℝᵈ) = χ_m(ℝᵈ))에 기댄다. 이 정리와 정리 8.1의 환원은 논문을 읽고 받아들인 것이며 따로 검증하지 않았다.
- 검증기는 하나다. 독립 검토(코드와 수식 점검, 무작위 데이터로 항등식 확인, 덧셈 정리·모멘트·도함수 수치 확인)에서 건전성 오류는 없었다.
  2차 Taylor 덮기와 공 위 Bessel 값 처리를 바꾼 뒤 현재 검증기로 두 번째 독립 검토를 했다(공 포함 무작위 시험 61,500점, 도함수·꼬리 전개를 mpmath와 비교,
  당시 d = 10 인증서 재실행 일치, 당시 여섯 차원 최종 상한 재계산). 오류는 없었다. 그 뒤 만든 큰 설정 인증서는 검토 쪽에서 다시 돌리지 않았다.
- η(허용 오차)는 차원별로 1e-7 ~ 2e-5이며 상한에 그대로 더해져 있다.
- 매개변수(L, K, 반지름)를 더 키우면 더 내려갈 가능성이 크다.
- 2026-12-22 웹 검색 기준으로 Davies 이후 5~10차원 m₁을 개선한 결과는 찾지 못했다.

## 인용

- J. Davies, Measurable obstructions for unmeasurable colourings, arXiv:2610.12301.
- K. T. Wong, The measurable chromatic number of three-dimensional Euclidean space is at least eight, arXiv:2612.19123; Zenodo doi:10.5281/zenodo.24761764 (고정점 구면 방식의 출처).
- C. Bachoc, A. Passuello, A. Thiery, The density of sets avoiding distance 1 in Euclidean space, DCG 53 (2015).
- F. M. de Oliveira Filho, F. Vallentin, JEMS 12 (2010); C. Bachoc, F. Vallentin, JAMS 21 (2008).
- DLMF 10.49.2; G. N. Watson, A Treatise on the Theory of Bessel Functions, §13.74 (Nicholson).
