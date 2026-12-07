#!/usr/bin/env python
"""决策框架的 50 行 Streamlit Demo（本地运行；部署需外部账号）。

运行：
  pip install streamlit
  streamlit run streamlit_app.py

输入阳性数、cohesion、CI 与 EF5_div CI，实时给出 NO_BUY / 相对排序 / 可承诺 / 降级 四档结论。
阈值来自本项目实测，不是经验值。
"""
import streamlit as st

st.set_page_config(page_title="虚拟筛选可行性评估", layout="wide")
st.title("虚拟筛选可行性评估（v5.40.0）")
st.caption("阈值来源：10,000 次置换 + 8 配置留一排序 + 6 规模×3 种子标定")

c1, c2 = st.columns(2)
with c1:
    n_pos = st.number_input("已知阳性数", 3, 60, 8)
    co = st.number_input("阳性内部相似度 cohesion", 0.0, 1.0, 0.336, 0.01)
    co_lo = st.number_input("cohesion CI 下界", 0.0, 1.0, 0.2115, 0.01)
    co_hi = st.number_input("cohesion CI 上界", 0.0, 1.0, 0.5077, 0.01)
with c2:
    ci_lo = st.number_input("EF5_div CI 下界", 0.0, 20.0, 0.3, 0.1)
    scaf = st.number_input("Top10 骨架数", 1, 10, 4)
    loo = st.number_input("留一排序质量 LOO（可选）", 0.0, 1.0, 0.856, 0.01)

amb = co_lo <= 0.30 <= co_hi
if n_pos < 12 and amb:
    st.error("结论：NO_BUY —— 阳性不足且 cohesion 跨阈值；先补 2 个以上阳性再评估。")
elif co < 0.20:
    st.warning("结论：只做相对排序 —— 阳性跨多个系列，ECFP4 无同系列先验。")
else:
    if scaf < 3:
        st.warning("结论：降级买 2 个同骨架、取代基不同的分子"
                   "（TPSA≥20 或 logP≥1 或 MW≥80），并声明骨架多样性不足。")
    elif ci_lo >= 1:
        st.success("结论：买 Top5，强制覆盖 ≥3 个骨架；CI 下界≥1，可承诺至少 1 个有效分子。")
    else:
        st.info("结论：买 Top5，强制覆盖 ≥3 个骨架；定位为探针，不承诺命中。"
                "首轮终点 IC50≤10 μM。")

st.markdown("---")
st.markdown("**三原则**：先审计后排序 / 先算力后承诺 / 先探针后验证。")
st.caption("注意：本工具只给可行性判断，不替代湿实验；cohesion CI 跨阈值时一律先扩阳性集。")
