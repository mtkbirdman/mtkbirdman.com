# 解説図の作図コード

## 元コードと再構築コード

- `glider_outline.py`: 第3稿で作成した共通滑空機の元コード（上面、側面、正面）。`glider-three-view.svg` はその時の図。
- `common.py`, `standard_atmosphere.py`, `aerodynamics.py`, `flight_mechanics.py`, `flight_instruments.py`, `weight_and_balance.py`, `generate.py`: v1.1.2で再構築したコード。過去の個別図の元コードは取得できなかったため、承認図に基づいて近い模式図を生成する。個々の座標やラベルの配置は同一ではない。
- 正式な公開図は `explanation-fig/` 内の承認済みHTMLから抽出した29 PNG（2026年6月版15図、2024年8月版の新規5図、2023年7月版の新規9図）。再生成した図と混同しない。
- v1.1.3で追加した `boundary_layer`, `boundary_layer_separation`, `wing_geometry`（aerodynamics.py）、`maccready_ring`, `airspeed_indicator_markings`（flight_instruments.py）は実際に2024年8月版の作図に使用したコードをFigureを返す関数へ整理したもの。元の数値モデル・描画設定を保持する。フォント等の環境差でPNGが完全一致するとは限らない。

## 作図

リポジトリルートから実行:

```powershell
python -m pip install -r tools/requirements.txt
python tools/figures/generate.py --help
python tools/figures/generate.py
python tools/figures/generate.py --figure glider-polar --output authoring/generated-figures
```

31種類のPNGとSVGを生成する。公開図と異なる出力先に生成する。フォントは日本語に対応するフォントを自動探索し、必要に応じて環境変数 `PPL_QUIZ_FONT` にフォントファミリー名を設定する。フォントファイルは同梱しない。SVGはフォント環境差を抑えるため文字をパスとして出力する。

## 再利用

共通滑空機 `draw_glider(ax, view, origin=(0,0), scale=1, rotation=0, aileron_colors=None, lw=.95)` はMatplotlibのAxesに描く。機体形状・向き・単位はモジュール先頭のドキュメント参照。図は一般的な15 m級滑空機の模式形状であり、特定の機種の寸法や性能を示さない。各関数はFigureを返し、生成スクリプトでファイルに書き出す。数値モデルは仮定を明記し、標準大気モデル以外は教育用の例示値である。各再生成図について、利用先の問題との整合性と画像表示をレビューしてから承認原稿に取り込むこと。


## v1.1.4で追加した作図関数

| モジュール | 作図関数 |
|---|---|
| `aerodynamics.py` | `pressure_center`, `reflex_camber`, `reflex_camber_moment`, `incidence_and_aoa`, `boundary_layer_transition`, `wingtip_vortices`, `winglet_effect` |
| `flight_mechanics.py` | `water_ballast_polar` |
| `flight_instruments.py` | `altimeter_setting_error` |

第3稿の実際の作図コードを移植した。圧力分布は仮定した模式モデル、境界層遷移は層流・乱流モデル間の模式的な補間、NACA25112の風洞試験値はReport 537 Fig. 10からの概算（詳細は関数内のコメント参照）。NACA4412のデータはReport 563 Table II。風洞補正条件の完全な一致は保証しない。`reflex_camber_moment` は任意翼型の解析器ではない。新規9図は150 dpiで保存する。公開用PNGは常に承認済みHTMLを原本とする。

### 高度計規正値の誤差

リポジトリルートで、Pythonから作図関数を呼び出す例：

```python
import sys
from pathlib import Path
sys.path.insert(0, str(Path('tools/figures').resolve()))
from common import configure, plt
from flight_instruments import altimeter_correction, altimeter_setting_error

configure()
# 規正値が低い例（海面付近の近似）、標高500 ft
conditions = dict(qnh=30.02, setting=29.82,
                  indicated_altitude_ft=1500, ground_elevation_ft=500)
print(altimeter_correction(**conditions))  # (200.0, 1700.0, 1200.0)
fig = altimeter_setting_error(**conditions)
output = Path('authoring/generated-figures')
output.mkdir(parents=True, exist_ok=True)
for ext in ('png', 'svg'):
    fig.savefig(output / f'altimeter-example.{ext}', dpi=150)
plt.close(fig)
```

`altimeter_correction` は符号付き補正量、補正後の指示高度、対地高度の近似値（ft）を返す。`pressure_unit='inHg'` は1,000 ft/inHg、`'hPa'` は30 ft/hPaを既定とし、`feet_per_pressure_unit` で問題指定の換算係数を選べる。単位を変更するときは両圧力値も変換する。両既定係数は試験用の丸めた近似値であり、厳密に相互変換されるものではない。温度偏差は対象外。数値は有限値、規正値及び換算係数は正とする。作図では地表面より下の機体位置は入力エラーとする。誤差なし、正負の補正、標高が0以外、気圧差が小さい条件に対応する。承認済み問17の条件では元のレイアウトをそのまま再現し、それ以外では近接する高度目盛の重なりを防ぐ汎用レイアウトを使う。`show_calculation=False` で計算表示を省略できる。気圧変化の問題は同じ計算を利用し、必要に応じて別の図を作成する。

`incidence_and_aoa(incidence_deg=12., alpha_deg=30.)` は1/4翼弦点を共通の交点とする。現在の模式図では 0 <= incidence <= 20、incidence <= alpha <= 40（deg）の範囲を対象とする。`water_ballast_polar(weight_ratio=1.44, A=.000026, B=16.0)` は小滑空角近似の沈下率 w=A V³+B/V に基づく図（Vはm/s、wはm/s）。重量比1以上、A/Bは正を指定する。いずれも既定値が第3稿の図に対応する。変更条件の図は使用前に確認する。
