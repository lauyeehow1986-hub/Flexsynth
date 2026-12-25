# Star & Fan Relational Synthesis Order Theory

## 1. Dual Interpretations of "Hub-and-Spoke" Star Schemas

1. **Kimball Star ($D_1, \dots, D_k \rightarrow F$):**
   - Root tables are dimensions $D_j$ (in-degree 0); central Fact table $F$ holds foreign keys $(fk_1, \dots, fk_k)$.
   - Number of valid topological sorts is $k!$ (for dimensions before $F$).
   - Because $D_1, \dots, D_k$ are synthesized independently, all cross-dimension association is mediated through $F$'s joint distribution $P(fk_1, \dots, fk_k, X_F)$, which is sensitive to FK visit order $(fk_{\sigma(1)}, \dots, fk_{\sigma(k)})$.

2. **Entity-Centric Hub-and-Spoke Fan ($H \rightarrow S_1, \dots, S_k$):**
   - Root table is entity hub $H$; spokes $S_j$ each hold a foreign key to $H$.
   - Standard parent-first synthesis enforces $P(S_1, \dots, S_k \mid H) = \prod_{j=1}^k P(S_j \mid H)$, breaking cross-spoke covariance beyond baseline attributes of $H$.
   - **Remediation (Sequential Cross-Spoke Summary Propagation):** Synthesize spokes along an ordered chain $\pi = (S_{(1)}, \dots, S_{(k)})$. After synthesizing $S_{(j)}$, compute compact hub-level aggregates $A_j(H)$ (count, presence, mean/max, modal category) and attach them as temporary parent predictors before synthesizing $S_{(j+1)}$.

## 2. Error Propagation Decomposition

For each child table $C$ with parent set $P$:
- $E_{\text{total}} = d\big((P_{\text{real}}, C_{\text{real}}),\, (P_{\text{syn}}, C_{\text{syn}})\big)$
- $E_{\text{oracle}} = d\big((P_{\text{real}}, C_{\text{real}}),\, (P_{\text{real}}, C_{\text{oracle}})\big)$
- $E_{\text{prop}} = E_{\text{total}} - E_{\text{oracle}}$, $\quad \rho_{\text{prop}} = \frac{\max(0, E_{\text{prop}})}{E_{\text{total}}}$, $\quad \alpha_{\text{amp}} = \frac{\max(0, E_{\text{prop}})}{E_{\text{parent}}}$
- $\rho_{\text{prop}} < 0.35 \Rightarrow$ **Child Model Bottleneck**; $\rho_{\text{prop}} > 0.65 \Rightarrow$ **Upstream Propagation**; otherwise **Compounding Both**.
