# Stability report

Jacobian (note the sign of the (1,3) entry, -gamma S/(a+S)):

```
[          P*S*gamma   P*gamma     /    S\   S*r                               >
[-I*beta + --------- - ------- + r*|1 - -| - ---       -S*beta                 >
[                 2     S + a      \    K/    K                                >
[          (S + a)                                                             >
[                                                                              >
[                    I*beta                       -P*m + S*beta - mu           >
[                                                                              >
[                P*alpha1*gamma                       P*alpha2*m      I*alpha2 >

>      -S*gamma              ]
>      ---------             ]
>        S + a               ]
>                            ]
>                            ]
>        -I*m                ]
>                            ]
> *m + S*alpha1*gamma - delta]
```

## Equilibria (symbolic)

- E0 = (0, 0, 0)
- E1 = (0, delta/(alpha2*m), -mu/m)
- E2 = (K, 0, 0)
- E3 = (delta/(alpha1*gamma), 0, r*(K*alpha1*gamma - delta)*(a*alpha1*gamma + delta)/(K*alpha1**2*gamma**3))
- E4 = (mu/beta, r*(K*beta - mu)/(K*beta**2), 0)
- E5, E6: interior points with S* the two roots of a quadratic, I* = (delta - alpha1 gamma S*)/(alpha2 m), P* = (beta S* - mu)/m

## Eigenvalues and stability conditions

- E0: eigenvalues [r, -mu, -delta]. Always a saddle (r > 0).
- E2: eigenvalues [K*beta - mu, K*alpha1*gamma - delta, -r]. Stable iff beta K < mu and alpha1 gamma K < delta.
- E4: the predator direction gives lambda = J33 = alpha1*gamma*mu/beta + alpha2*m*r/beta - delta - alpha2*m*mu*r/(K*beta**2).
  The (S, I) block has trace -mu*r/(K*beta) < 0 and determinant mu*r*(K*beta - mu)/(K*beta), positive whenever E4 is feasible (beta K > mu).
  So E4 is stable iff beta K > mu and J33 < 0, i.e. alpha1 gamma mu / beta + alpha2 m r (beta K - mu)/(beta^2 K) < delta (the predator cannot invade the pest-virus equilibrium).
- E3: the infection direction gives lambda = J22 = (-K*alpha1**2*gamma**3*mu + K*alpha1*beta*delta*gamma**2 - m*r*(K*alpha1*gamma - delta)*(a*alpha1*gamma + delta))/(K*alpha1**2*gamma**3); the virus can invade the pest-predator equilibrium only if this is positive. The (S, P) block decides whether pests and predators settle or oscillate.

## At the project parameters

r = 1, K = 3, beta = 0.7, gamma = 4, a = 1, m = 4, mu = 0.1, alpha1 = 1, alpha2 = 0.9, delta = 3

| Equilibrium | (S*, I*, P*) | Feasible | Eigenvalues | Type |
|---|---|---|---|---|
| E0 | (0.0000, 0.0000, 0.0000) | yes | 1.0000, -0.1000, -3.0000 | saddle |
| E1 | (0.0000, 0.8333, -0.0250) | no | 0.5477, -0.5477, 0.5167 | saddle |
| E2 | (3.0000, 0.0000, 0.0000) | yes | -1.0000, 2.0000, 9.0000 | saddle |
| E3 | (0.7500, 0.0000, 0.3281) | yes | 0.0357+1.4996i, 0.0357-1.4996i, -0.8875 | saddle, spiralling |
| E4 | (0.1429, 1.3605, 0.0000) | yes | -0.0238+0.3077i, -0.0238-0.3077i, 2.4694 | saddle, spiralling |
| E5 | (-0.181-1.063j, 1.035+1.181j, -0.057-0.186j) | no | n/a | not real |
| E6 | (-0.181+1.063j, 1.035-1.181j, -0.057+0.186j) | no | n/a | not real |

**No feasible equilibrium is stable at these parameters**, so trajectories cannot settle and keep oscillating. Around E3 the infected pest decays (infection eigenvalue -0.8875 < 0): the virus dies out and the pest-predator pair cycles.
