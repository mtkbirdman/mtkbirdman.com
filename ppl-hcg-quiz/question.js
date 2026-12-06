// 各ショートコードのクイズを独立して初期化する。
// WordPressがフッターでこのスクリプトを読み込むため、HTMLは生成済み。
for (const [rootIndex, root] of [...document.querySelectorAll('.ppl-hcg-quiz')].entries()) {
    const questions = JSON.parse(root.querySelector('.ppl-hcg-quiz-data').textContent);
    const select = root.querySelector('.ppl-hcg-quiz-select');
    const message = root.querySelector('.ppl-hcg-quiz-message');
    const panel = root.querySelector('.ppl-hcg-quiz-panel');
    const label = root.querySelector('.ppl-hcg-quiz-label');
    const number = root.querySelector('.ppl-hcg-quiz-number');
    const statement = root.querySelector('.ppl-hcg-quiz-statement');
    const figure = root.querySelector('.ppl-hcg-quiz-figure');
    const optionButtons = [...root.querySelectorAll('.ppl-hcg-quiz-options button')];
    const answerButtons = [...root.querySelectorAll('button[data-choice]')];
    const nextButton = root.querySelector('.ppl-hcg-quiz-next');
    const answer = root.querySelector('.ppl-hcg-quiz-answer');
    const explanation = root.querySelector('.ppl-hcg-quiz-explanation');

    let selectedQuestions = [];
    let index = 0;

    // 年月・科目別の出題範囲をCSVの登場順で追加する。
    for (const name of new Set(questions.map(question => question.label))) {
        const option = document.createElement('option');
        option.value = name;
        option.dataset.mode = 'label';
        option.textContent = name;
        select.append(option);
    }

    // 出題範囲の選択、重複除去、シャッフル、最初の問題の表示。
    function startQuiz() {
        const mode = select.selectedOptions[0].dataset.mode;
        const value = select.value;
        selectedQuestions = questions.filter(question =>
            mode === 'all' ||
            (mode === 'subject' && question.subject === value) ||
            (mode === 'label' && question.label === value)
        );

        // 年月・科目別はCSVの順番と全問題を維持する。
        if (mode !== 'label') {
            // 図が欠けた問題はシャッフルから除外。年月・科目別では原典の問番号を維持する。
            // 問題文、選択肢、正答、画像、科目が一致する場合だけ重複扱いとする。
            const unique = new Map();
            for (const question of selectedQuestions) {
                if (question.figureMissing) continue;
                const key = JSON.stringify([
                    question.subject, question.statement.trim(), question.options.map(option => option.trim()),
                    question.answer, question.figure
                ]);
                const previous = unique.get(key);
                // 同一問題の解説が承認済みなら、その出題版を優先する。
                if (!previous || (!previous.explanation && question.explanation)) unique.set(key, question);
            }
            selectedQuestions = [...unique.values()];

            // Fisher–Yates法：残っている要素から均等に1つ選ぶ。
            for (let i = selectedQuestions.length - 1; i > 0; i--) {
                const j = Math.floor(Math.random() * (i + 1));
                [selectedQuestions[i], selectedQuestions[j]] = [selectedQuestions[j], selectedQuestions[i]];
            }
        }

        index = 0;
        panel.hidden = selectedQuestions.length === 0;
        message.hidden = !panel.hidden;
        message.textContent = panel.hidden ? '選択した範囲に問題がありません。' : '';
        if (!panel.hidden) showQuestion();
    }

    // 問題を表示し、前の問題の採点結果をすべてリセットする。
    function showQuestion() {
        const question = selectedQuestions[index];
        label.textContent = question.label;
        number.textContent = question.number;
        statement.textContent = question.statement;
        optionButtons.forEach((button, i) => {
            button.textContent = question.options[i];
            button.hidden = i >= question.optionCount;
        });

        figure.replaceChildren();
        figure.hidden = question.figure === '-';
        if (question.figureMissing) {
            figure.textContent = '問題の図が未収録のため、採点せず次の問題に進んでください。';
        } else if (!figure.hidden) {
            const image = document.createElement('img');
            image.alt = '問題の図';
            image.addEventListener('error', () => {
                if (selectedQuestions[index] !== question || !figure.contains(image)) return;
                image.replaceWith('問題の図を読み込めませんでした。採点せず次の問題に進んでください。');
                if (nextButton.disabled) {
                    for (const button of answerButtons) button.disabled = true;
                    nextButton.disabled = false;
                }
            }, { once: true });
            image.src = root.dataset.figureUrl + encodeURIComponent(question.figure);
            figure.append(image);
        }

        for (const button of answerButtons) {
            button.classList.remove('is-correct', 'is-incorrect');
            button.removeAttribute('aria-disabled');
            button.disabled = question.figureMissing || button.hidden;
        }
        answer.textContent = '';
        explanation.replaceChildren();
        explanation.hidden = true;
        nextButton.disabled = !question.figureMissing;
    }

    select.addEventListener('change', startQuiz);

    // 選択肢・「分からない」を共通の採点処理で扱う。
    for (const button of answerButtons) {
        button.addEventListener('click', () => {
            if (!nextButton.disabled || button.hidden || button.disabled) return; // 採点は1問につき1回だけ。

            const question = selectedQuestions[index];
            const correctAnswer = question.answer;
            const isCorrect = Number(button.dataset.choice) === correctAnswer;
            if (!isCorrect) button.classList.add('is-incorrect');
            optionButtons[correctAnswer - 1].classList.add('is-correct');
            answer.textContent = isCorrect ? '正解' : '不正解';

            for (const answerButton of answerButtons) {
                answerButton.setAttribute('aria-disabled', 'true');
            }
            nextButton.disabled = false;

            // 解説未登録でも従来どおり採点・次問への移動ができる。
            if (!question.explanation) return;
            const heading = document.createElement('h3');
            heading.textContent = '解説';
            explanation.append(heading);
            for (const block of question.explanation.blocks) {
                if (block.html !== undefined) {
                    const content = document.createElement('div');
                    // PHP側で許可タグに限定している。
                    content.innerHTML = block.html;
                    explanation.append(content);
                } else {
                    const figure = document.createElement('figure');
                    const image = document.createElement('img');
                    image.alt = block.alt;
                    image.src = root.dataset.explanationFigureUrl + encodeURIComponent(block.figure);
                    figure.append(image);
                    if (block.caption) {
                        const caption = document.createElement('figcaption');
                        caption.textContent = block.caption;
                        figure.append(caption);
                    }
                    explanation.append(figure);
                }
            }
            // 脚注のIDは同一ページの別クイズや既存記事と衝突させない。
            const prefix = `ppl-hcg-quiz-${rootIndex}-${question.id}-`;
            const footnoteIds = new Map();
            for (const target of explanation.querySelectorAll('[id]')) {
                const original = target.id;
                target.id = prefix + original;
                footnoteIds.set(original, target.id);
            }
            for (const anchor of explanation.querySelectorAll('a[href^="#"]')) {
                const id = anchor.getAttribute('href').slice(1);
                if (footnoteIds.has(id)) anchor.setAttribute('href', '#' + footnoteIds.get(id));
                else anchor.removeAttribute('href');
            }
            for (const [title, links, ordered] of [
                ['関連記事', question.explanation.related_articles, false],
                ['参考文献', question.explanation.references, true]
            ]) {
                if (!links.length) continue;
                const heading = document.createElement('h4');
                heading.textContent = title;
                const list = document.createElement(ordered ? 'ol' : 'ul');
                list.className = ordered ? 'ppl-hcg-quiz-references' : 'ppl-hcg-quiz-related';
                for (const [linkIndex, link] of links.entries()) {
                    const item = document.createElement('li');
                    const anchor = document.createElement('a');
                    anchor.href = link.url;
                    anchor.textContent = link.title;
                    if (ordered) item.append(`[${linkIndex + 1}] `);
                    item.append(anchor);
                    list.append(item);
                }
                explanation.append(heading, list);
            }
            explanation.hidden = false;
        });
    }

    nextButton.addEventListener('click', () => {
        index = (index + 1) % selectedQuestions.length;
        showQuestion();
    });

    startQuiz();
}
