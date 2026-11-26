function showModal() {
    document.getElementById('cvModal').style.display = 'block';
    document.getElementById('cvModalOverlay').style.display = 'block';
}

function hideModal() {
    document.getElementById('cvModal').style.display = 'none';
    document.getElementById('cvModalOverlay').style.display = 'none';
}

function playSound() {
    var audio = document.getElementById('sound');
    var button = document.querySelector('.listen');
    audio.currentTime = 0;
    audio.play();
    if (button) {
        button.classList.add('playing');
        audio.onended = function () { button.classList.remove('playing'); };
    }
}

/* The photos are a Bernoulli bandit, one arm per photo.
   Each visit shuffles the means; a click pulls an arm and may pay out an egg. */
document.addEventListener('DOMContentLoaded', function () {
    var arms = Array.prototype.slice.call(document.querySelectorAll('.arm'));
    var stat = document.getElementById('banditStat');
    var hint = document.getElementById('banditHint');
    if (!arms.length || !stat || !hint) return;

    var K = arms.length;
    var MEANS = arms.map(function (_, k) { return Math.round((2 * k + 1) / (2 * K) * 10) / 10; });
    var REVEAL_AFTER = 2 * K;
    var WORDS = ['zero', 'one', 'two', 'three', 'four', 'five', 'six', 'seven', 'eight'];
    var INVITE = 'A ' + (WORDS[K] || K) + '-armed bandit. Click a photo to pull.';
    var means, best, pulls, eggs, regret, revealed;

    function deal() {
        means = MEANS.slice();
        for (var i = means.length - 1; i > 0; i--) {
            var j = Math.floor(Math.random() * (i + 1));
            var tmp = means[i]; means[i] = means[j]; means[j] = tmp;
        }
        best = Math.max.apply(null, means);
        pulls = 0; eggs = 0; regret = 0; revealed = false;
        arms.forEach(function (arm) {
            arm.removeAttribute('data-mean');
            arm.classList.remove('best');
        });
        hint.textContent = INVITE;
        render();
    }

    function render() {
        stat.textContent = 'T = ' + pulls + ' · eggs ' + eggs + ' · regret ' + regret.toFixed(1);
        if (pulls >= REVEAL_AFTER && !revealed) {
            var button = document.createElement('button');
            button.type = 'button';
            button.textContent = 'reveal the means';
            button.addEventListener('click', reveal);
            stat.appendChild(button);
        }
    }

    function reveal() {
        revealed = true;
        arms.forEach(function (arm, i) {
            arm.setAttribute('data-mean', 'μ = ' + means[i]);
            arm.classList.toggle('best', means[i] === best);
        });
        hint.textContent = 'Click any photo to reshuffle and play again.';
        render();
    }

    function pull(i) {
        if (revealed) { deal(); return; }
        var arm = arms[i];
        var win = Math.random() < means[i];
        pulls += 1;
        if (win) eggs += 1;
        regret += best - means[i];

        arm.classList.remove('pulled');
        void arm.offsetWidth;               // restart the animation
        arm.classList.add('pulled');

        var pop = document.createElement('span');
        pop.className = win ? 'pop' : 'pop miss';
        pop.innerHTML = win ? '+1 <span class="egg"></span>' : '+0';
        arm.appendChild(pop);
        pop.addEventListener('animationend', function () { pop.remove(); });

        render();
    }

    arms.forEach(function (arm, i) {
        arm.addEventListener('click', function () { pull(i); });
    });
    deal();
});
