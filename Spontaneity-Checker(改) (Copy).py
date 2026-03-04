import streamlit as st
import pandas as pd  # ← 追加
import re
from collections import Counter

# --- データベース読み込み関数 (追加) ---
@st.cache_data
def load_thermo_db():
    try:
        # 先ほど作成したCSVファイルを読み込みます
        df = pd.read_csv("thermo_db.csv")
        db = {}
        for _, row in df.iterrows():
            comp = row['compound']
            if comp not in db:
                db[comp] = []
            db[comp].append({
                "label": row['state_label'],
                "h": row['h'],
                "s": row['s']
            })
        return db
    except FileNotFoundError:
        return {}

THERMO_DB = load_thermo_db()

# --- 熱力学計算ロジック ---
def parse_formula(formula):
    stack = [Counter()]
    i = 0
    while i < len(formula):
        char = formula[i]
        if char in '[(':
            stack.append(Counter())
            i += 1
        elif char in '])':
            inner_counts = stack.pop()
            i += 1
            num_match = re.match(r'\d+', formula[i:])
            multiplier = int(num_match.group()) if num_match else 1
            if num_match: i += len(num_match.group())
            for el, count in inner_counts.items():
                stack[-1][el] += count * multiplier
        else:
            match = re.match(r'([A-Z][a-z]*)(\d*)', formula[i:])
            if match:
                el, count_str = match.groups()
                count = int(count_str) if count_str else 1
                stack[-1][el] += count
                i += len(match.group())
            else:
                i += 1
    return stack[0]

def parse_side(side_str):
    compounds = {}
    total_elements = Counter()
    parts = [p.strip() for p in side_str.split('+')]
    for part in parts:
        match = re.match(r'(\d*)(.*)', part)
        coeff_str, formula = match.groups()
        coeff = int(coeff_str) if coeff_str else 1
        compounds[formula] = coeff
        element_counts = parse_formula(formula)
        for el, count in element_counts.items():
            total_elements[el] += count * coeff
    return compounds, total_elements

# --- Streamlit UI設定 ---
st.set_page_config(page_title="化学反応自発性判定ツール", layout="centered")

st.title("化学反応 自発性判定ツール")

# 【追加】免責事項とガイド
with st.expander("⚠️ はじめにお読みください（免責事項・使い方）"):
    st.warning("""
    **【免責事項】**
    * 本ツールは教育・シミュレーションの補助を目的としており、計算結果の正確性は保証されません。
    * 現実の安全性判断には、必ず専門の文献や化学便覧、MSDSを併用してください。
    * 本ツールの利用により生じた損害について、開発者は一切の責任を負いません。
    """)
    st.info("""
    **【使い方】**
    1. **反応式の入力**: `2H2 + O2 = 2H2O` のように入力します（錯体の `[]` や 括弧 `()` にも対応）。
    2. **データの入力**: 元素バランスが正しいと、入力欄が表示されます。
    3. **判定**: 温度を入力してボタンを押すと $\Delta G$ を計算し、自発性を判定します。
    """)

# ① 反応式の入力
st.subheader("1. 化学反応式の入力")
equation = st.text_input("反応式を入力", placeholder="例: 2NH4NO3 + C = CO2 + 2N2 + 4H2O", label_visibility="collapsed")
if equation:
    if '=' not in equation:
        st.error("エラー: 反応式には必ず '=' を含めてください。")
    else:
        try:
            # 1. 反応式の解析
            left, right = equation.split('=')
            reactants, l_el = parse_side(left)
            products, r_el = parse_side(right)

            if l_el != r_el:
                st.error("元素数が一致しません。")
                c1, c2 = st.columns(2)
                c1.write("**左辺の原子数:**")
                c1.json(dict(l_el))
                c2.write("**右辺の原子数:**")
                c2.json(dict(r_el))
            else:
                st.success("反応式のバランスが確認されました。")

                # ② データ入力エリア
                st.subheader("2. 熱力学データの入力")
                st.info("💡 データベースにある物質は、状態を選択すると自動入力されます。")
                
                unique_compounds = list(dict.fromkeys(list(reactants.keys()) + list(products.keys())))
                h_vals = {}
                s_vals = {}
                FIXED_OPTIONS = ["Solid", "Liquid", "Gas"] # 固定の選択肢

                # 表のヘッダー
                cols = st.columns([1.5, 2, 1.5, 1.5])
                cols[0].write("**物質**")
                cols[1].write("**状態(DB)**")
                cols[2].write("**ΔfH° (kJ/mol)**")
                cols[3].write("**S° (J/K·mol)**")

                for comp in unique_compounds:
                    c1, c2, c3, c4 = st.columns([1.5, 2, 1.5, 1.5])
                    c1.markdown(f"**{comp}**")
                    
                    # 1. DBにある状態のリストを取得
                    db_states = THERMO_DB.get(comp, [])
                    db_labels = [s['label'] for s in db_states] # 例: ["Gas", "Liquid"]
                    
                    # 2. FIXED_OPTIONSの中で、最初にDBに見つかる状態を初期値にする
                    # DBに何もなければ "Solid" をデフォルトにする
                    default_idx = 0
                    for i, opt in enumerate(FIXED_OPTIONS):
                        if opt in db_labels:
                            default_idx = i
                            break

                    # 状態選択（初期値を index=default_idx で指定）
                    selected_label = c2.selectbox(
                        f"状態_{comp}", 
                        options=FIXED_OPTIONS, 
                        index=default_idx, 
                        key=f"sel_{comp}", 
                        label_visibility="collapsed"
                    )
                    
                    # 3. 選択されたラベルに基づいてデータを抽出
                    target = next((s for s in db_states if s['label'] == selected_label), None)
                    
                    if target:
                        init_h, init_s = float(target['h']), float(target['s'])
                    else:
                        init_h, init_s = 0.0, 0.0
                        c2.caption(f"⚠️ {selected_label}未登録")

                    # 数値入力欄
                    h_vals[comp] = c3.number_input(
                        f"h_{comp}", value=init_h, key=f"h_in_{comp}_{selected_label}", 
                        label_visibility="collapsed", format="%.1f"
                    )
                    s_vals[comp] = c4.number_input(
                        f"s_{comp}", value=init_s, key=f"s_in_{comp}_{selected_label}", 
                        label_visibility="collapsed", format="%.1f"
                    )

                # ③ 温度と計算
                st.divider()
                st.subheader("3. 条件設定と実行")
                temp_c = st.number_input("反応温度 (°C)", value=25.0, step=1.0)
                temp_k = temp_c + 273.15

                if st.button("自発性を判定する", type="primary", use_container_width=True):
                    delta_h = sum(h_vals[c]*n for c,n in products.items()) - sum(h_vals[c]*n for c,n in reactants.items())
                    delta_s = (sum(s_vals[c]*n for c,n in products.items()) - sum(s_vals[c]*n for c,n in reactants.items())) / 1000
                    delta_g = delta_h - (temp_k * delta_s)

                    st.subheader("📊 計算結果")
                    c_res1, c_res2, c_res3 = st.columns(3)
                    c_res1.metric("反応エンタルピー ΔH", f"{delta_h:.2f} kJ/mol")
                    c_res2.metric("反応エントロピー ΔS", f"{delta_s*1000:.2f} J/K·mol")
                    c_res3.metric("ギブス自由エネルギー ΔG", f"{delta_g:.2f} kJ/mol")

                    if delta_g < -0.01:
                        st.success(f"### 判定: 自発的に進行します\n温度 {temp_k:.2f} K において、ΔG < 0 です。")
                    elif delta_g > 0.01:
                        st.error(f"### 判定: 非自発的です\n温度 {temp_k:.2f} K において、ΔG > 0 です。")
                    else:
                        st.warning(f"### 判定: 平衡状態にあります")

        except Exception as e:
            # ここが重要！tryに対するエラー処理の閉じタグのような役割です。
            st.error(f"解析中にエラーが発生しました。入力した化学式が正しいか確認してください。 (詳細: {e})")
